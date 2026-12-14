"""Persistent local cache for read-only cohort expression and clinical metadata."""

import json
import logging
import os
import pickle
import re
import shutil
import stat
import sys
from collections.abc import Iterator
from contextlib import ExitStack, contextmanager
from dataclasses import replace
from functools import lru_cache, partial
from hashlib import sha256
from importlib.metadata import version
from pathlib import Path
from tempfile import TemporaryDirectory, TemporaryFile

import numpy as np
import pandas as pd

from .cohort import CohortData, load_cohort

log = logging.getLogger(__name__)
_BOOT_DIRECTORY = re.compile(r"boot-[0-9a-f]{32}")
# The old persistent and boot layouts used these loader fingerprints. Their
# published artifacts are compatible with these exact parsers and dependencies.
# Review the aliases when changing the disk artifact formats.
_COMPATIBLE_LOADER_REVISIONS = {
    # Metadata-only reads and column projection do not change the stored shards.
    "2a86c0761aac53adcf0c385a997dfdac450d4968b48c6d6c894edde03f533167": (
        "6789135c7c37741dbd18d3fe1481ada6d161738cfd57afc3ab03a5849d23f6fd",
    ),
    "ee50e8e4b3d0a043f00b2ffa14e7bf5a1f264a0a039a2530ee7c22fe9ada179d": (
        "6df1a054babd0ca7fb3b25e3ca8095a0f71ef15e25e0e899c2b9930cc798a5ba",
        "f2085c56d74f895bccdaf32a894d613e34fe15e7e1afb20124cf3b284b6df5e8",
    ),
}
_MISSING = (OSError, EOFError, ValueError, pickle.UnpicklingError, KeyError, TypeError)
_CHUNK_ROWS = 512
_MAPPED_BYTES = 32 * 1024**2


def project_cache_directory() -> Path:
    default = Path(__file__).resolve().parents[1] / ".cohort-cache"
    return Path(os.environ.get("SURVSIG_COHORT_CACHE_DIR", str(default))).expanduser().absolute()


def _file_revision(path: Path) -> tuple | None:
    try:
        info = path.stat()
    except FileNotFoundError:
        return None
    return (info.st_dev, info.st_ino, info.st_size, info.st_mtime_ns, info.st_ctime_ns)


@lru_cache(maxsize=1)
def _loader_revisions() -> tuple[str, tuple[str, ...]]:
    parsers = sha256()
    for name in ("cohort.py", "lung.py", "tcga.py"):
        parsers.update(Path(__file__).with_name(name).read_bytes())
    current = parsers.copy()
    current.update(Path(__file__).read_bytes())
    dependencies = (sys.version_info[:2], np.__version__, pd.__version__, version("openpyxl"))
    dependency_bytes = repr(dependencies).encode()
    current.update(dependency_bytes)
    parsers.update(dependency_bytes)
    return current.hexdigest(), _COMPATIBLE_LOADER_REVISIONS.get(parsers.hexdigest(), ())


def _source_revision(paths: tuple[Path, ...], *, loader: str | None = None) -> str:
    revisions = tuple((path, _file_revision(path)) for path in paths)
    return sha256(repr((loader or _loader_revisions()[0], revisions)).encode()).hexdigest()


def cohort_revision(root: Path, cohort: str) -> str:
    """Include required and optional data sources in the in-memory cache key."""
    root = Path(root).resolve()
    if cohort == "TCGA":
        from .tcga import tcga_source_paths

        return _source_revision(tcga_source_paths(root))
    from .lung import lung_source_paths

    return _source_revision(lung_source_paths(root, cohort))


def _ensure_private_directory(path: Path) -> None:
    path.mkdir(mode=0o700, parents=True, exist_ok=True)
    info = path.lstat()
    if not stat.S_ISDIR(info.st_mode) or info.st_uid != os.getuid() or info.st_mode & 0o022:
        raise OSError(f"Use a writable cohort cache directory owned by this user: {path}")


@contextmanager
def _lock(path: Path) -> Iterator[None]:
    import fcntl

    descriptor = os.open(path, os.O_CREAT | os.O_RDWR | os.O_NOFOLLOW, 0o600)
    with os.fdopen(descriptor, "rb") as handle:
        fcntl.flock(handle, fcntl.LOCK_EX)
        yield


def _cache_directory(base: Path) -> Path:
    directory = base / "sources"
    _ensure_private_directory(base)
    _ensure_private_directory(directory)
    return directory


def _link_cache_entry(source: Path, destination: Path) -> None:
    info = source.lstat()
    # The boot directory enclosing these files is private. Child permissions
    # can reflect the user's umask without allowing other users into the tree.
    if info.st_uid != os.getuid():
        raise OSError(f"Unsafe legacy cohort cache entry: {source}")
    if stat.S_ISDIR(info.st_mode):
        destination.mkdir(mode=0o700)
        for item in source.iterdir():
            if not item.name.startswith("."):
                _link_cache_entry(item, destination / item.name)
    elif stat.S_ISREG(info.st_mode):
        os.link(source, destination, follow_symlinks=False)
    else:
        raise OSError(f"Unexpected legacy cohort cache entry: {source}")


def _adopt_compatible_entry(destination: Path, stem: str, paths: tuple[Path, ...], suffix: str = "") -> None:
    compatible = _loader_revisions()[1]
    if not compatible or destination.exists():
        return
    names = [f"{stem}-{_source_revision(paths, loader=loader)}{suffix}" for loader in compatible]
    directory = destination.parent
    previous_folders = [directory, *(
        path for path in directory.parent.iterdir() if _BOOT_DIRECTORY.fullmatch(path.name)
    )]
    for folder in previous_folders:
        try:
            info = folder.lstat()
            if not stat.S_ISDIR(info.st_mode) or info.st_uid != os.getuid() or info.st_mode & 0o077:
                continue
            old = next((folder / name for name in names if (folder / name).exists()), None)
            if old is None:
                continue
            # Published entries are immutable. Link the files so both app versions
            # can read them and the migration does not duplicate large arrays.
            with TemporaryDirectory(prefix=".migration-", dir=directory) as scratch:
                stage = Path(scratch) / destination.name
                _link_cache_entry(old, stage)
                stage.rename(destination)
            return
        except OSError:
            continue


def _read_lung_entry(path: Path, cohort: str) -> CohortData:
    # This file is written by this application inside its user-owned cache.
    with (path / "metadata.pkl").open("rb") as handle:
        index, columns, annotations, survival, subtype_fields = pickle.load(handle)
    mmap_path = path / "expression.npy"
    if mmap_path.is_file():
        expression = pd.DataFrame(
            np.load(mmap_path, mmap_mode="r", allow_pickle=False),
            index=index, columns=columns, copy=False,
        )
    else:
        expression = pd.read_pickle(path / "expression.pkl")
    return CohortData(cohort, expression, annotations, survival, "OS", subtype_fields)


def _write_lung_entry(path: Path, data: CohortData) -> None:
    expression = data.expression
    dtypes = expression.dtypes.unique()
    if len(dtypes) == 1 and isinstance(dtypes[0], np.dtype) and dtypes[0].kind in "fiub":
        np.save(path / "expression.npy", expression.to_numpy(copy=False), allow_pickle=False)
    else:
        # A dense common dtype would change heterogeneous input columns.
        expression.to_pickle(path / "expression.pkl")
    with (path / "metadata.pkl").open("wb") as handle:
        pickle.dump(
            (expression.index, expression.columns, data.annotations, data.survival, data.subtype_fields),
            handle, protocol=pickle.HIGHEST_PROTOCOL,
        )


def _cached_lung(
    root: Path, cohort: str, endpoint: str, exclude: bool, directory: Path, revision: str,
) -> CohortData:
    from .lung import lung_source_paths, lung_with_scope

    path = directory / f"{cohort}-{revision}"
    try:
        data = _read_lung_entry(path, cohort)
    except _MISSING:
        with _lock(directory / f".{cohort}.lock"):
            _adopt_compatible_entry(path, cohort, lung_source_paths(root, cohort))
            try:
                data = _read_lung_entry(path, cohort)
            except _MISSING:
                if path.is_dir():
                    shutil.rmtree(path)
                base = load_cohort(root, cohort, exclude=False)
                with TemporaryDirectory(prefix=".lung-", dir=directory) as scratch:
                    work = Path(scratch) / "cohort"
                    work.mkdir()
                    _write_lung_entry(work, base)
                    if cohort_revision(root, cohort) != revision:
                        raise OSError(f"{cohort} source files changed during the cache build.")
                    work.rename(path)
                del base
                data = _read_lung_entry(path, cohort)
    return lung_with_scope(data, endpoint=endpoint, exclude=exclude)


def _catalog_path(directory: Path) -> Path:
    return directory / "genes.json"


def _read_catalog(directory: Path) -> pd.Index:
    metadata = json.loads(_catalog_path(directory).read_text(encoding="utf-8"))
    return pd.Index(
        [gene if gene is not None else np.nan for gene in metadata["genes"]],
        name=metadata["name"], dtype=metadata["dtype"],
    )


def _shard_path(directory: Path, tumor: str) -> Path:
    return directory / ("tumor-" + sha256(tumor.encode()).hexdigest()[:20])


def _read_shard(
    path: Path, samples: pd.Index, gene_count: int,
) -> tuple[np.ndarray, np.ndarray]:
    metadata = json.loads((path / "samples.json").read_text(encoding="utf-8"))
    if metadata != samples.tolist():
        raise ValueError("The cached TCGA sample columns changed.")
    rows = np.load(path / "rows.npy", allow_pickle=False)
    if (
        rows.ndim != 1 or rows.dtype != np.int64
        or (rows.size and (rows[0] < 0 or rows[-1] >= gene_count or (np.diff(rows) <= 0).any()))
    ):
        raise ValueError("The cached TCGA gene positions are invalid.")
    shape = (rows.size, len(samples))
    values_path = path / "values.bin"
    if values_path.stat().st_size != np.dtype("float64").itemsize * shape[0] * shape[1]:
        raise ValueError("The cached TCGA matrix size is invalid.")
    values = (
        np.memmap(values_path, dtype=np.float64, mode="r", shape=shape)
        if rows.size
        else np.empty(shape, dtype=np.float64)
    )
    return rows, values


def _write_tcga_shards(
    expression_path: Path, gene_column: str, samples: pd.Index,
    missing: dict[str, pd.Index], directory: Path, catalog: pd.Index | None,
) -> None:
    from .tcga import _scale_expression, tcga_expression_parser

    with TemporaryDirectory(prefix=".tcga-", dir=directory) as scratch:
        stage = Path(scratch)
        destinations = {tumor: _shard_path(stage, tumor) for tumor in missing}
        columns = {tumor: samples.get_indexer(group) for tumor, group in missing.items()}
        positions: dict[str, list[np.ndarray]] = {tumor: [] for tumor in missing}
        names = []
        index_dtype = str(pd.Index([], dtype=str).dtype)
        parser_options = tcga_expression_parser(gene_column, samples)
        with ExitStack() as stack:
            files = {}
            for tumor, path in destinations.items():
                path.mkdir()
                files[tumor] = stack.enter_context((path / "values.bin").open("wb"))
            chunks = stack.enter_context(
                pd.read_csv(expression_path, chunksize=_CHUNK_ROWS, **parser_options)
            )
            for chunk in chunks:
                scaled = _scale_expression(chunk)
                offset = len(names)
                index = chunk.index.str.upper()
                index_dtype = str(index.dtype)
                names.extend(index)
                for tumor, file in files.items():
                    part = scaled if len(files) == 1 else scaled[:, columns[tumor]]
                    keep = ~np.isnan(part).all(axis=1)
                    (part if keep.all() else part[keep]).tofile(file)
                    positions[tumor].append(np.flatnonzero(keep) + offset)

        genes = pd.Index(names, name=gene_column, dtype=index_dtype)
        if catalog is not None and not genes.equals(catalog):
            raise OSError("The TCGA gene catalog changed during the cache build.")
        if catalog is None:
            metadata = {
                "name": genes.name, "dtype": str(genes.dtype),
                "genes": [None if pd.isna(gene) else str(gene) for gene in genes],
            }
            _catalog_path(stage).write_text(json.dumps(metadata), encoding="utf-8")
            _catalog_path(stage).replace(_catalog_path(directory))

        for tumor, path in destinations.items():
            parts = positions[tumor]
            rows = np.concatenate(parts) if parts else np.empty(0, dtype=np.int64)
            np.save(path / "rows.npy", rows, allow_pickle=False)
            (path / "samples.json").write_text(json.dumps(missing[tumor].tolist()), encoding="utf-8")
            destination = _shard_path(directory, tumor)
            if destination.is_dir():
                shutil.rmtree(destination)
            path.rename(destination)


def _expression_buffer(shape):
    """Keep large cross-shard selections reclaimable without publishing a user file."""
    size = shape[0] * shape[1] * np.dtype(np.float64).itemsize
    if size >= _MAPPED_BYTES and hasattr(os, "posix_fallocate"):
        try:
            with TemporaryFile() as output:
                # Reserve the space before mapping to avoid a SIGBUS on a full disk.
                os.posix_fallocate(output.fileno(), 0, size)
                return np.memmap(output, mode="r+", dtype=np.float64, shape=shape, order="F")
        except OSError:
            log.warning("Temporary storage unavailable. Assembling the TCGA selection in RAM.")
    return np.empty(shape, dtype=np.float64, order="F")


def _assemble_tcga_expression(
    genes: pd.Index, sample_types: pd.Series, groups: dict[str, pd.Index],
    shards: dict[str, tuple[np.ndarray, np.ndarray]],
    selected: pd.Index | None = None,
) -> pd.DataFrame:
    # Retain the gene union of the loaded tumor types, even when a subtype
    # removes every sample in one type. Preserve the source sample order.
    columns = sample_types.index if selected is None else selected
    if len(shards) == 1 and selected is None:
        rows, values = next(iter(shards.values()))
    else:
        included = np.zeros(len(genes), dtype=bool)
        for group_rows, _ in shards.values():
            included[group_rows] = True
        rows = np.flatnonzero(included)
        values = _expression_buffer((len(rows), len(columns)))
        for tumor, (group_rows, matrix) in shards.items():
            dest_cols = columns.get_indexer(groups[tumor])
            keep = dest_cols >= 0
            if not keep.any():
                continue
            all_columns = keep.all()
            if not all_columns:
                dest_cols = dest_cols[keep]
            dest_rows = np.searchsorted(rows, group_rows)
            if len(dest_rows) != len(rows):
                missing = np.ones(len(rows), dtype=bool)
                missing[dest_rows] = False
                values[np.ix_(missing, dest_cols)] = np.nan
            for start in range(0, len(dest_rows), _CHUNK_ROWS):
                block = slice(start, start + _CHUNK_ROWS)
                values[np.ix_(dest_rows[block], dest_cols)] = matrix[block] if all_columns else matrix[block, keep]
        values.setflags(write=False)
    return pd.DataFrame(values, index=genes.take(rows), columns=columns, copy=False)


def _read_tcga_expression(
    path: Path, gene_column: str, sample_types: pd.Series, *, directory: Path, selected=None,
) -> pd.DataFrame:
    groups = {
        tumor: sample_types.index[sample_types.eq(tumor)]
        for tumor in sample_types.unique()
    }

    def find():
        try:
            genes = _read_catalog(directory)
        except _MISSING:
            return None, {}
        shards = {}
        for tumor, samples in groups.items():
            try:
                shards[tumor] = _read_shard(_shard_path(directory, tumor), samples, len(genes))
            except _MISSING:
                continue
        return genes, shards

    genes, shards = find()
    if len(shards) != len(groups):
        with _lock(directory / ".write.lock"):
            genes, shards = find()
            missing = {tumor: samples for tumor, samples in groups.items() if tumor not in shards}
            if missing:
                if genes is None:
                    for stale in directory.glob("tumor-*"):
                        if stale.is_dir():
                            shutil.rmtree(stale)
                missing_columns = sample_types.index[sample_types.isin(missing)]
                _write_tcga_shards(path, gene_column, missing_columns, missing, directory, genes)
                genes, shards = find()
    if genes is None or len(shards) != len(groups):
        raise OSError("The selected TCGA cache shards are incomplete.")
    return _assemble_tcga_expression(genes, sample_types, groups, shards, selected)


def _metadata_columns(path, gene_column, sample_types):
    return pd.DataFrame(columns=sample_types.index, dtype=float)


def selected_tcga_expression(root, metadata, samples):
    """Read only the admitted columns from the same immutable tumor shards."""
    from .tcga import tcga_source_paths

    root = Path(root).resolve()
    if not metadata.cache_token or metadata.cache_token != cohort_revision(root, "TCGA"):
        raise ValueError("The TCGA data changed. Refresh the selection before analysing it.")
    if not samples.is_unique or not samples.isin(metadata.expression.columns).all():
        raise ValueError("The selected TCGA samples do not match this cohort.")
    paths = tcga_source_paths(root)[:2]
    directory = _cache_directory(project_cache_directory()) / f"TCGA-{_source_revision(paths)}"
    _ensure_private_directory(directory)
    path = paths[0]
    import csv
    with path.open(encoding="utf-8-sig", newline="") as stream:
        gene = next(csv.reader(stream))[0] or "Unnamed: 0"
    matrix = _read_tcga_expression(
        path, gene, metadata.annotations["type"], directory=directory, selected=samples,
    )
    if metadata.cache_token != cohort_revision(root, "TCGA"):
        raise ValueError("The TCGA data changed during loading. Refresh the selection.")
    return matrix


def _cached_tcga_labels(source: Path, *, directory: Path) -> dict[str, str]:
    from .tcga import _read_display_mapping

    if not source.is_file():
        return {}
    revision = _source_revision((source,))
    path = directory / f"tcga-labels-{revision}.json"

    def read():
        pairs = json.loads(path.read_text(encoding="utf-8"))
        return {np.nan if key is None else key: value for key, value in pairs}

    try:
        return read()
    except _MISSING:
        with _lock(directory / ".tcga-labels.lock"):
            _adopt_compatible_entry(path, "tcga-labels", (source,), ".json")
            try:
                return read()
            except _MISSING:
                labels = _read_display_mapping(source)
                pairs = [(None if pd.isna(key) else key, value) for key, value in labels.items()]
                with TemporaryDirectory(prefix=".tcga-labels-", dir=directory) as scratch:
                    work = Path(scratch) / path.name
                    work.write_text(json.dumps(pairs, allow_nan=False), encoding="utf-8")
                    if _source_revision((source,)) != revision:
                        raise OSError("The TCGA display mapping changed during the cache build.")
                    work.replace(path)
                return labels


def _cached_tcga_table(source: Path, reader, *, directory: Path, name: str) -> pd.DataFrame:
    revision = _source_revision((source,))
    path = directory / f"tcga-{name}-{revision}.pkl"

    def read():
        # These artifacts are generated inside this application's user-owned cache.
        table = pd.read_pickle(path)
        if not isinstance(table, pd.DataFrame):
            raise TypeError(f"Invalid cached TCGA table: {name}")
        return table

    try:
        return read()
    except _MISSING:
        with _lock(directory / f".tcga-{name}.lock"):
            try:
                return read()
            except _MISSING:
                table = reader(source)
                with TemporaryDirectory(prefix=f".tcga-{name}-", dir=directory) as scratch:
                    work = Path(scratch) / path.name
                    table.to_pickle(work)
                    if _source_revision((source,)) != revision:
                        raise OSError(f"The TCGA {name} table changed during the cache build.")
                    work.replace(path)
                return table


def disk_cached_tcga_tumor_types(root: Path) -> tuple[str, ...]:
    from .tcga import _read_clinical_table, tcga_tumor_types

    try:
        directory = _cache_directory(project_cache_directory())
        return tcga_tumor_types(
            root, clinical_reader=partial(
                _cached_tcga_table, reader=_read_clinical_table, directory=directory, name="clinical",
            ),
        )
    except OSError:
        return tcga_tumor_types(root)


def load_disk_cached_cohort(
    root: Path, cohort: str, *, endpoint: str = "OS", exclude: bool = True,
    tumor_types: tuple[str, ...] = (), cache_dir: Path | None = None, metadata_only: bool = False,
) -> CohortData:
    """Open or build a local cache without persisting user-selected sample combinations."""
    root = Path(root).resolve()
    target = project_cache_directory() if cache_dir is None else Path(cache_dir).absolute()
    options = {"endpoint": endpoint, "exclude": exclude, "tumor_types": tumor_types}
    if cohort != "TCGA" and tumor_types:
        return load_cohort(root, cohort, **options)
    try:
        directory = _cache_directory(target)
        for _ in range(2):
            revision = cohort_revision(root, cohort)
            if cohort == "TCGA":
                from .tcga import (
                    _read_clinical_table,
                    _read_molecular_table,
                    load_tcga,
                    tcga_source_paths,
                )

                # Molecular annotations and labels never require rewriting expression.
                expression_sources = tcga_source_paths(root)[:2]
                expression_revision = _source_revision(expression_sources)
                shards = directory / f"TCGA-{expression_revision}"
                if not shards.exists():
                    with _lock(directory / ".tcga-sources.lock"):
                        _adopt_compatible_entry(shards, "TCGA", expression_sources)
                _ensure_private_directory(shards)
                data = load_tcga(
                    root, tumor_types, endpoint=endpoint,
                    expression_reader=_metadata_columns if metadata_only else partial(_read_tcga_expression, directory=shards),
                    display_mapping_reader=partial(_cached_tcga_labels, directory=directory),
                    clinical_reader=partial(
                        _cached_tcga_table, reader=_read_clinical_table, directory=directory, name="clinical",
                    ),
                    molecular_reader=partial(
                        _cached_tcga_table, reader=_read_molecular_table, directory=directory, name="molecular",
                    ),
                )
            else:
                data = _cached_lung(root, cohort, endpoint, exclude, directory, revision)
            if cohort_revision(root, cohort) == revision:
                return replace(data, cache_token=revision)
        raise OSError(f"{cohort} source files changed while the cache was being opened.")
    except OSError as error:
        if metadata_only:
            # Never fall back to reading the entire expression file before admission.
            raise OSError("TCGA metadata cache is unavailable. Check the cache directory.") from error
        log.warning("Loading %s directly because the disk cache is unavailable. %s", cohort, error)
        return load_cohort(root, cohort, **options)
