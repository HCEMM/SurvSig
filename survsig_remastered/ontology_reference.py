"""Read-only, revision-aware human annotation snapshots. Never fetch data here."""

import hashlib
import json
import os
import re
from collections.abc import Mapping
from dataclasses import dataclass, field
from functools import lru_cache
from pathlib import Path
from types import MappingProxyType

import numpy as np
from scipy.sparse import csr_matrix

GO_ASPECTS = ("BP", "MF", "CC")
PATHWAY_DATABASES = ("REACTOME", "MEDICUS", "KEGG")
INDEX_VERSION = 1
MEDICUS_LICENSE = "https://creativecommons.org/licenses/by-sa/4.0/"
MEDICUS_SOURCE = "https://www.gsea-msigdb.org/gsea/msigdb/human/collections.jsp"
MEDICUS_CREDIT = ("KEGG MEDICUS © 2009–2023 Kanehisa Laboratories via MSigDB C2:CP:KEGG_MEDICUS. "
                  "Entrez GMT indexed, duplicate pairs removed and labels reformatted.")


@dataclass(frozen=True, eq=False)
class Reference:
    aspect: str
    revision: str
    release: str
    symbols: Mapping[str, tuple[str, ...]]
    gene_ids: tuple[str, ...]
    term_ids: tuple[str, ...]
    names: tuple[str, ...]
    matrix: csr_matrix
    metadata: tuple[tuple[str, str | int], ...] = ()


def membership_index(terms, members):
    """Build the same sorted sparse membership matrix on disk and in a private session."""
    genes = sorted(set().union(*(members[t] for t in terms)), key=int)
    lookup = {gene: pos for pos, gene in enumerate(genes)}
    offsets = np.zeros(len(terms) + 1, dtype=np.int32)
    offsets[1:] = np.cumsum([len(members[t]) for t in terms])
    indices = np.empty(offsets[-1], dtype=np.int32)
    for i, term in enumerate(terms):
        indices[offsets[i] : offsets[i + 1]] = sorted(map(lookup.__getitem__, members[term]))
    matrix = csr_matrix((np.ones_like(indices), indices, offsets), shape=(len(terms), len(genes)))
    return tuple(genes), matrix


def reference_directory() -> Path:
    default = Path(__file__).resolve().parents[1] / ".ontology-cache"
    return Path(os.environ.get("SURVSIG_ONTOLOGY_DIR", default)).expanduser().absolute()


def sha256_file(path: Path) -> str:
    with path.open("rb") as handle:
        return hashlib.file_digest(handle, "sha256").hexdigest()


def _stamp(path: Path) -> tuple:
    stat = path.stat()
    return stat.st_dev, stat.st_ino, stat.st_size, stat.st_mtime_ns, stat.st_ctime_ns


@lru_cache(maxsize=4)
def _manifest(directory: Path, revision: str, stamp: tuple) -> dict:
    data = (directory / "manifest.json").read_bytes()
    if hashlib.sha256(data).hexdigest() != revision:
        raise ValueError("Invalid annotation manifest checksum")
    meta = json.loads(data)
    if meta["index_version"] != INDEX_VERSION or meta["taxon"] != 9606:
        raise ValueError("Incompatible human annotation index")
    return meta


@lru_cache(maxsize=32)
def _verify(path: Path, expected: str, stamp: tuple) -> None:
    if sha256_file(path) != expected:
        raise ValueError(f"Invalid annotation checksum for {path.name}")


def _snapshot(directory: Path, revision: str, aspect: str) -> dict:
    meta = _manifest(directory, revision, _stamp(directory / "manifest.json"))
    for name in (
        "symbols.json",
        f"{aspect}.json",
        f"{aspect}.indices.npy",
        f"{aspect}.indptr.npy",
        f"{aspect}.data.npy",
    ):
        path = directory / name
        _verify(path, meta["files"][name], _stamp(path))
    return meta


def _active(aspect: str) -> tuple[Path, str]:
    if aspect not in (*GO_ASPECTS, *PATHWAY_DATABASES):
        raise ValueError(f"Unknown annotation aspect: {aspect}")
    db = "GO" if aspect in GO_ASPECTS else aspect
    root = reference_directory()
    revision = (root / f"{db}.current").read_text().strip()
    if not re.fullmatch("[0-9a-f]{64}", revision):
        raise ValueError(f"Invalid {db} reference revision")
    directory = root / revision
    _snapshot(directory, revision, aspect)
    return directory, revision


def reference_revision(aspect: str) -> str:
    """Check availability without building a matrix. Hash each file once per change."""
    return _active(aspect)[1]


@dataclass(frozen=True)
class _SymbolSource:
    """Share dictionaries by verified content across independent reference releases."""

    checksum: str
    path: Path = field(compare=False)


@lru_cache(maxsize=3)
def _symbols(source: _SymbolSource) -> Mapping[str, tuple[str, ...]]:
    raw = json.loads(source.path.read_bytes())
    return MappingProxyType({symbol: tuple(ids) for symbol, ids in raw.items()})


def symbol_map():
    """Borrow a verified HGNC dictionary without loading any pathway matrix."""
    for aspect in ("BP", *PATHWAY_DATABASES):
        try:
            directory, revision = _active(aspect)
            meta = _manifest(directory, revision, _stamp(directory / "manifest.json"))
            digest = meta["files"]["symbols.json"]
            return digest, _symbols(_SymbolSource(digest, directory / "symbols.json"))
        except (OSError, KeyError, ValueError, RuntimeError):
            continue
    raise ValueError("Custom gene sets require an installed human reference with a valid HGNC dictionary.")


@lru_cache(maxsize=len(GO_ASPECTS) + len(PATHWAY_DATABASES))
def _read(directory: Path, revision: str, aspect: str) -> Reference:
    meta = _manifest(directory, revision, _stamp(directory / "manifest.json"))
    labels = json.loads((directory / f"{aspect}.json").read_bytes())
    genes = tuple(labels["gene_ids"])
    terms = tuple(labels["term_ids"])
    names = tuple(labels["names"])
    if not genes or not terms or len(names) != len(terms):
        raise ValueError(f"Incomplete {aspect} reference")
    arrays = tuple(
        np.load(directory / f"{aspect}.{name}.npy", mmap_mode="r", allow_pickle=False)
        for name in ("data", "indices", "indptr")
    )
    matrix = csr_matrix(arrays, shape=(len(terms), len(genes)), copy=False)
    if not matrix.has_canonical_format or not np.all(matrix.data == 1):
        raise ValueError(f"Invalid {aspect} term membership matrix")
    symbols = _symbols(_SymbolSource(meta["files"]["symbols.json"], directory / "symbols.json"))
    metadata = ()
    if aspect == "MEDICUS":
        metadata = (
            ("Source", meta["sources"]["gmt"]["source"]),
            ("GMT_SHA256", meta["sources"]["gmt"]["sha256"]),
            ("GeneSets", len(terms)),
            ("Attribution", meta["annotation"]),
            ("License", meta["license"]),
        )
    return Reference(aspect, revision, meta["release"], symbols, genes, terms, names, matrix, metadata)


def load_reference(aspect: str) -> Reference:
    """Load one aspect from an immutable snapshot, shared across sessions."""
    return _read(*_active(aspect), aspect)
