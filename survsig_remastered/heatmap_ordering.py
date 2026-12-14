"""Ordering for the legacy numeric expression heatmap's split dendrograms."""

import re
from concurrent.futures import ThreadPoolExecutor
from ctypes import CDLL, POINTER, byref, c_char_p, c_int32, c_void_p
from ctypes.util import find_library
from dataclasses import dataclass
from functools import cmp_to_key
from numbers import Integral, Real
from os import cpu_count

import numpy as np
import pandas as pd
from scipy.spatial.distance import cdist, pdist

_MAX_DISTANCE_WORKERS = 8
_MIN_PARALLEL_PAIR_VALUES = 50_000_000


@dataclass(frozen=True)
class DendrogramOrder:
    """An oriented SciPy linkage with leaves indexing original_ids."""

    original_ids: pd.Index
    ordered_ids: pd.Index
    linkage: np.ndarray


@dataclass(frozen=True)
class AxisOrder:
    """The displayed order and its child and parent dendrograms."""

    order: pd.Index
    slices: dict[str, DendrogramOrder]
    parent: DendrogramOrder | None


@dataclass(frozen=True)
class ExpressionOrder:
    rows: AxisOrder
    columns: AxisOrder


def expression_order(
    matrix: pd.DataFrame,
    row_split: pd.Series | None = None,
    column_split: pd.Series | None = None,
    *,
    cluster_slices: bool = True,
) -> ExpressionOrder:
    """Apply the legacy expression heatmap's complete-linkage ordering.

    Supply splits in cluster-table order. A split can subset its axis, and
    its index is the input order for ties. A categorical split supplies
    explicit factor levels. The original matrix index and column IDs are
    retained in all outputs.
    """
    if not matrix.index.is_unique or not matrix.columns.is_unique:
        raise ValueError("Expression row and column IDs must be unique.")
    row_ids = _split_ids(matrix.index, row_split)
    column_ids = _split_ids(matrix.columns, column_split)
    if row_ids.empty or column_ids.empty:
        raise ValueError("Expression clustering requires rows and columns.")
    if not row_ids.equals(matrix.index) or not column_ids.equals(matrix.columns):
        matrix = matrix.loc[row_ids, column_ids]

    values = matrix.to_numpy(dtype=np.float64, na_value=np.nan)
    if np.isinf(values).any():
        raise ValueError("Expression values must be finite or missing.")
    return ExpressionOrder(
        rows=_axis_order(values, row_ids, row_split, "Genes", cluster_slices),
        columns=_axis_order(values.T, column_ids, column_split, "Patients", cluster_slices),
    )


def _split_ids(ids: pd.Index, split: pd.Series | None) -> pd.Index:
    if split is None:
        return ids
    if not split.index.is_unique or not split.index.isin(ids).all():
        raise ValueError("Split IDs must be unique members of the expression axis.")
    return ids.take(ids.get_indexer(split.index))


def _axis_order(
    values: np.ndarray,
    ids: pd.Index,
    split: pd.Series | None,
    default_label: str,
    cluster_slices: bool,
) -> AxisOrder:
    labels, levels = _split_labels(split, len(ids), default_label)
    slices = {}
    profiles = []
    for level in levels:
        positions = np.flatnonzero(labels == level)
        block = values if len(positions) == len(ids) else values[positions]
        child, order = _tree(block, ids.take(positions), -_mean(block, axis=1))
        slices[level] = child
        if cluster_slices and len(levels) > 1:
            profiles.append(_mean(block[order], axis=0))

    parent = None
    if profiles:
        centers = np.asarray(profiles)
        # ComplexHeatmap 2.18.0 passes its feature-by-slice matrix as the
        # reorder weights. R uses the first K elements in column-major order.
        parent, _ = _tree(centers, pd.Index(levels), centers.ravel()[: len(levels)])
        slices = {level: slices[level] for level in parent.ordered_ids}

    ordered_ids = [tree.ordered_ids for tree in slices.values()]
    return AxisOrder(ordered_ids[0].append(ordered_ids[1:]), slices, parent)


def _split_labels(
    split: pd.Series | None, size: int, default_label: str
) -> tuple[np.ndarray, list[str]]:
    if split is None:
        return np.full(size, default_label), [default_label]
    missing = split.isna().to_numpy()
    labels = np.asarray([_group_label(label) for label in split])
    if isinstance(split.dtype, pd.CategoricalDtype):
        present = set(labels[~missing])
        levels = [
            text
            for label in split.cat.categories
            if (text := _group_label(label)) in present
        ]
        levels = list(dict.fromkeys(levels))
    else:
        levels = _character_sort(list(dict.fromkeys(labels[~missing])))
    if missing.any() and "NA" not in levels:
        levels.append("NA")
    return labels, levels


def _group_label(value: object) -> str:
    if pd.isna(value):
        return "NA"
    if isinstance(value, (bool, np.bool_)):
        return "TRUE" if value else "FALSE"
    if isinstance(value, Integral):
        return str(value)
    if isinstance(value, Real):
        if value == 0:
            return "0"
        if np.isinf(value):
            return "Inf" if value > 0 else "-Inf"
        decimal = np.format_float_positional(value, precision=15, unique=False, fractional=False, trim="-")
        scientific = np.format_float_scientific(value, precision=14, unique=False, trim="-", exp_digits=2)
        return min((decimal, scientific), key=len)
    return str(value)


def _character_sort(labels: list[str]) -> list[str]:
    """Use the root ICU collation of R's C.UTF-8 locale when present."""
    if len(labels) < 2:
        return labels
    name = find_library("icui18n")
    if name is None:
        return sorted(labels)
    try:
        library = CDLL(name)
        version = re.search(r"\.(\d+)(?:\.|$)", name)
        suffix = f"_{version[1]}" if version else ""
        open_collator = getattr(library, f"ucol_open{suffix}")
        compare_utf8 = getattr(library, f"ucol_strcollUTF8{suffix}")
        close_collator = getattr(library, f"ucol_close{suffix}")
    except (AttributeError, OSError):
        return sorted(labels)

    open_collator.argtypes = [c_char_p, POINTER(c_int32)]
    open_collator.restype = c_void_p
    compare_utf8.argtypes = [c_void_p, c_char_p, c_int32, c_char_p, c_int32, POINTER(c_int32)]
    compare_utf8.restype = c_int32
    close_collator.argtypes = [c_void_p]
    close_collator.restype = None

    error = c_int32()
    collator = open_collator(b"root", byref(error))
    if not collator:
        return sorted(labels)
    encoded = {label: label.encode("utf-8") for label in labels}

    def compare(first: str, second: str) -> int:
        left, right = encoded[first], encoded[second]
        return compare_utf8(collator, left, len(left), right, len(right), byref(c_int32()))

    try:
        return sorted(labels, key=cmp_to_key(compare))
    finally:
        close_collator(collator)


def _mean(values: np.ndarray, *, axis: int) -> np.ndarray:
    if not np.isnan(values).any():
        return np.mean(values, axis=axis, dtype=np.longdouble).astype(np.float64)
    totals = np.nansum(values, axis=axis, dtype=np.longdouble)
    counts = np.count_nonzero(~np.isnan(values), axis=axis)
    averages = np.full(totals.shape, np.nan, dtype=np.longdouble)
    np.divide(totals, counts, out=averages, where=counts > 0)
    return averages.astype(np.float64)


def _tree(
    values: np.ndarray, ids: pd.Index, weights: np.ndarray
) -> tuple[DendrogramOrder, np.ndarray]:
    if len(ids) == 1:
        return DendrogramOrder(ids, ids, np.empty((0, 4))), np.array([0])

    distances = _euclidean_distances(values)
    linkage = _complete_linkage(distances, weights)
    leaf_order = _ordered_leaves(linkage)
    return DendrogramOrder(ids, ids.take(leaf_order), linkage), leaf_order


def _euclidean_distances(values: np.ndarray) -> np.ndarray:
    if not np.isnan(values).any():
        size, feature_count = values.shape
        workers = min(_MAX_DISTANCE_WORKERS, cpu_count() or 1, size - 1)
        pair_values = (size * (size - 1) // 2) * feature_count
        if workers > 1 and pair_values >= _MIN_PARALLEL_PAIR_VALUES:
            distances = _parallel_euclidean_distances(values, workers)
        else:
            distances = pdist(values, metric="euclidean")
    else:
        size, feature_count = values.shape
        distances = np.empty(size * (size - 1) // 2, dtype=np.float64)
        position = 0
        for index in range(size - 1):
            delta = values[index + 1 :] - values[index]
            measured = np.count_nonzero(~np.isnan(delta), axis=1)
            if np.any(measured == 0):
                raise ValueError("Every clustered pair needs at least one shared measurement.")
            ratio = measured / feature_count
            np.square(delta, out=delta)
            batch = distances[position : position + len(delta)]
            np.sqrt(np.nansum(delta, axis=1) / ratio, out=batch)
            position += len(delta)

    if not np.isfinite(distances).all():
        raise ValueError("Euclidean clustering distances must be finite.")
    return distances


def _parallel_euclidean_distances(values: np.ndarray, workers: int) -> np.ndarray:
    """Compute the upper triangle in SciPy's condensed order."""
    size = len(values)
    rows = np.arange(size, dtype=np.intp)
    offsets = rows * (2 * size - rows - 1) // 2
    distances = np.empty(offsets[-1], dtype=np.float64)
    # Earlier rows contain more pairs. Balance workers by distance count.
    targets = np.linspace(0, distances.size, workers + 1, dtype=np.intp)
    bounds = np.searchsorted(offsets, targets)

    def fill(start: int, stop: int) -> None:
        for row in range(start, stop):
            output = distances[offsets[row] : offsets[row + 1]]
            # SciPy's Euclidean kernel releases the GIL. Each thread writes
            # disjoint slices of one buffer, with no square distance matrix.
            cdist(values[row : row + 1], values[row + 1 :], metric="euclidean", out=output[None, :])

    with ThreadPoolExecutor(max_workers=workers) as pool:
        for _ in pool.map(fill, bounds[:-1], bounds[1:]):
            pass
    return distances


def _complete_linkage(distances: np.ndarray, weights: np.ndarray) -> np.ndarray:
    """Use the lowest active representative on ties, then rotate each split."""
    size = len(weights)
    indices = np.arange(size)
    offsets = indices * size - indices * (indices + 1) // 2
    distance_to_neighbor = np.full(size, np.inf)
    closest = np.full(size, -1, dtype=np.intp)
    active = np.ones(size, dtype=bool)
    nodes = indices.copy()
    scores = np.empty(2 * size - 1, dtype=np.float64)
    scores[:size] = weights
    leaf_counts = np.ones(2 * size - 1, dtype=np.intp)

    def update_neighbor(index: int) -> None:
        candidates = distances[offsets[index] : offsets[index + 1]]
        offset = int(np.argmin(candidates))
        closest[index] = index + 1 + offset
        distance_to_neighbor[index] = candidates[offset]

    for index in range(size - 1):
        update_neighbor(index)

    linkage = np.empty((size - 1, 4), dtype=np.float64)
    for step in range(size - 1):
        survivor = int(np.argmin(distance_to_neighbor))
        removed = closest[survivor]
        left, right = sorted((nodes[survivor], nodes[removed]))
        left_score, right_score = scores[left], scores[right]
        if right_score < left_score or (np.isnan(left_score) and not np.isnan(right_score)):
            left, right = right, left
        node = size + step
        leaf_counts[node] = leaf_counts[left] + leaf_counts[right]
        scores[node] = (np.longdouble(left_score) + np.longdouble(right_score)) / 2
        linkage[step] = left, right, distance_to_neighbor[survivor], leaf_counts[node]
        nodes[survivor] = node

        active[removed] = False
        distance_to_neighbor[removed] = np.inf
        others = indices[active & (indices != survivor)]
        left_addresses = _distance_addresses(offsets, others, survivor)
        right_addresses = _distance_addresses(offsets, others, removed)
        distances[left_addresses] = np.maximum(distances[left_addresses], distances[right_addresses])
        distances[right_addresses] = np.inf
        distances[offsets[survivor] + removed - survivor - 1] = np.inf

        affected = active & ((closest == survivor) | (closest == removed))
        for index in np.flatnonzero(affected):
            update_neighbor(index)
    return linkage


def _distance_addresses(offsets: np.ndarray, others: np.ndarray, item: int) -> np.ndarray:
    first = np.minimum(others, item)
    return offsets[first] + np.maximum(others, item) - first - 1


def _ordered_leaves(linkage: np.ndarray) -> np.ndarray:
    size = len(linkage) + 1
    leaves = np.empty(size, dtype=np.intp)
    position = 0
    stack = [2 * size - 2]
    while stack:
        node = stack.pop()
        if node < size:
            leaves[position] = node
            position += 1
        else:
            left, right = linkage[node - size, :2]
            stack.extend((int(right), int(left)))
    return leaves
