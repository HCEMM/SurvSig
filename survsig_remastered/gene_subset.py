"""Reuse a session's current expression slice with bounded large-matrix copies."""

from dataclasses import dataclass
from pathlib import Path
from tempfile import NamedTemporaryFile

import numpy as np
import pandas as pd
import streamlit as st

_MMAP_MIN_BYTES = 32 * 1024**2
_CHUNK_BYTES = 8 * 1024**2


@dataclass(frozen=True)
class _Subset:
    revision: tuple
    expression: pd.DataFrame
    backing_file: Path | None


def expression_values(expression: pd.DataFrame) -> np.ndarray:
    """Keep homogeneous arrays in place, handling nullable and all-None columns."""
    values = expression.to_numpy(copy=False)
    if values.dtype.hasobject:
        return expression.apply(pd.to_numeric).to_numpy(dtype=float, na_value=np.nan)
    return values


def subset_expression(expression: pd.DataFrame, genes, *, complete: bool, keep_samples=False) -> pd.DataFrame:
    selected = expression.loc[expression.index.isin(genes)]
    if not complete:
        values = expression_values(selected)
        if keep_samples:
            return selected.loc[np.isfinite(values).any(axis=1)]
        if np.isinf(values).any():
            present = np.isfinite(values)
            return selected.loc[present.any(axis=1), present.any(axis=0)]
    # Keep the original pandas layout for exact downstream Z-score reductions.
    return selected.dropna(axis=0, how="all").dropna(axis=1, how="any" if complete else "all")


def _mapped_subset(expression, positions, cache_file, *, complete, keep_samples=False):
    values = expression.to_numpy(copy=False)
    width = values.shape[1]
    batch_size = max(1, _CHUNK_BYTES // (width * values.dtype.itemsize))
    samples = np.full(width, complete or keep_samples)
    keep_genes = np.zeros(len(positions), dtype=bool)
    for start in range(0, len(positions), batch_size):
        stop = start + batch_size
        batch = positions[start:stop]
        present = ~np.isnan(values[batch]) if complete else np.isfinite(values[batch])
        keep = present.any(axis=1)
        keep_genes[start:stop] = keep
        if complete:
            samples &= present[keep].all(axis=0)
        else:
            samples |= present.any(axis=0)

    positions = positions[keep_genes]
    columns = np.flatnonzero(samples)
    genes = expression.index.take(positions)
    samples = expression.columns.take(columns)
    if not len(genes) or not len(samples):
        return pd.DataFrame(index=genes, columns=samples, dtype=values.dtype), None

    from .session_artifacts import ensure_directory

    ensure_directory(cache_file.parent)
    with NamedTemporaryFile(dir=cache_file.parent, prefix=".subset-", delete=False) as file:
        temporary = Path(file.name)
    try:
        matrix = np.lib.format.open_memmap(
            temporary, mode="w+", dtype=values.dtype, shape=(len(genes), len(samples))
        )
        for start in range(0, len(positions), batch_size):
            stop = start + batch_size
            matrix[start:stop] = values[np.ix_(positions[start:stop], columns)]
        matrix.flush()
        del matrix
        temporary.replace(cache_file)
    finally:
        temporary.unlink(missing_ok=True)

    matrix = np.load(cache_file, mmap_mode="r", allow_pickle=False)
    return pd.DataFrame(matrix, index=genes, columns=samples, copy=False), cache_file


def clear_gene_subset(slot: str = "active") -> None:
    cached = st.session_state.pop(f"_gene_subset:{slot}", None)
    if cached is not None and cached.backing_file is not None:
        cached.backing_file.unlink(missing_ok=True)


def cached_gene_subset(
    expression: pd.DataFrame, genes, *, token: str | None, directory: Path,
    complete: bool, slot: str = "active",
) -> pd.DataFrame:
    """Keep one current slice per input role. Put large homogeneous slices on disk."""
    # Split the complete set of labelled reference IDs before inspecting
    # held-out values. Only the active handoff drops empty sample columns.
    keep_samples = slot == "finder-candidates" and not complete
    if token is None:
        clear_gene_subset(slot)
        return subset_expression(expression, genes, complete=complete, keep_samples=keep_samples)

    gene_set = frozenset(genes)
    revision = (token, directory, tuple(expression.index), tuple(expression.columns), gene_set, complete, keep_samples)
    key = f"_gene_subset:{slot}"
    cached = st.session_state.get(key)
    if isinstance(cached, _Subset) and cached.revision == revision:
        return cached.expression

    clear_gene_subset(slot)
    positions = np.flatnonzero(expression.index.isin(gene_set))
    dtypes = expression.dtypes.unique()
    backing_file = None
    if (
        len(dtypes) == 1 and isinstance(dtypes[0], np.dtype)
        and np.issubdtype(dtypes[0], np.floating)
        and len(positions) * expression.shape[1] * dtypes[0].itemsize >= _MMAP_MIN_BYTES
    ):
        try:
            selected, backing_file = _mapped_subset(
                expression, positions, directory / f".gene-subset-{slot}.npy", complete=complete,
                keep_samples=keep_samples,
            )
        except OSError:
            selected = subset_expression(expression, gene_set, complete=complete, keep_samples=keep_samples)
    else:
        selected = subset_expression(expression, gene_set, complete=complete, keep_samples=keep_samples)
    st.session_state[key] = _Subset(revision, selected, backing_file)
    return selected
