"""Pair and candidate-wise comparisons on sample-indexed measurements."""

import numpy as np
import pandas as pd
from scipy import stats
from scipy.special import ndtr, stdtr
from statsmodels.stats.multitest import multipletests


def _check_ids(left: pd.Index, right: pd.Index) -> None:
    if not left.is_unique or not right.is_unique:
        raise ValueError("Both inputs must have unique sample IDs.")


def _check_method(method: str) -> None:
    if method not in ("Pearson", "Spearman"):
        raise ValueError(f"Unknown correlation method {method!r}.")


def _adjust(p: np.ndarray) -> np.ndarray:
    adjusted = np.full(len(p), np.nan)
    valid = np.isfinite(p)
    if valid.any():
        adjusted[valid] = multipletests(p[valid], method="fdr_bh")[1]
    return adjusted


def correlate(x: pd.Series, y: pd.Series, method: str) -> tuple[int, float, float]:
    """Return n, coefficient and two-sided p for sample IDs finite on both axes."""
    _check_method(method)
    _check_ids(x.index, y.index)
    a = x.reindex(y.index).to_numpy(dtype=float, na_value=np.nan)
    b = y.to_numpy(dtype=float, na_value=np.nan)
    keep = np.isfinite(a) & np.isfinite(b)
    a, b = a[keep], b[keep]
    if len(a) < 2 or a.min() == a.max() or b.min() == b.max():
        return len(a), np.nan, np.nan
    test = stats.spearmanr if method == "Spearman" else stats.pearsonr
    r, p = test(a, b, alternative="two-sided")
    if not np.isfinite(r) or not np.isfinite(p):
        return len(a), np.nan, np.nan
    return len(a), float(r), float(p)


def scan_block_size(n_samples: int) -> int:
    """Target at most 2 MiB per float64 work array for ordinary cohorts."""
    return min(1024, max(1, 262144 // max(1, n_samples)))


def _spearman_rows(x: np.ndarray, ranked_y: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """Reproduce spearmanr's sample covariance and two-sided t test, one Y only."""
    n = len(ranked_y)
    ranks = stats.rankdata(x, axis=1, method="average")
    ranks -= (n + 1) / 2
    centered_y = ranked_y - (n + 1) / 2
    scale = 1 / (n - 1)
    covariance = np.einsum("ij,j->i", ranks, centered_y) * scale
    sx = np.sqrt(np.einsum("ij,ij->i", ranks, ranks) * scale)
    sy = np.sqrt(np.dot(centered_y, centered_y) * scale)
    r = np.clip(covariance / sy / sx, -1, 1)
    with np.errstate(divide="ignore"):
        t = r * np.sqrt((n - 2) / ((1 + r) * (1 - r)))
    return r, 2 * stdtr(n - 2, -np.abs(t))


def _scan_rows(
    x: np.ndarray, y: np.ndarray, method: str, ranked_y: np.ndarray | None = None,
) -> tuple[np.ndarray, np.ndarray]:
    """All rows here have exactly the same finite sample mask."""
    r, p = np.full(len(x), np.nan), np.full(len(x), np.nan)
    if len(y) < (3 if method == "Spearman" else 2) or y.min() == y.max():
        return r, p
    valid = x.min(axis=1) != x.max(axis=1)
    if not valid.any():
        return r, p
    rows = x if valid.all() else x[valid]
    if method == "Spearman":
        if ranked_y is None:
            ranked_y = stats.rankdata(y, method="average")
        r[valid], p[valid] = _spearman_rows(rows, ranked_y)
    else:
        r[valid], p[valid] = stats.pearsonr(rows, y[None, :], axis=1, alternative="two-sided")
    return r, p


def scan_correlations(
    frame: pd.DataFrame, y: pd.Series, method: str, *, block_size: int | None = None,
    exclude: str | None = None,
) -> pd.DataFrame:
    """Scan candidate rows in input order, omitting a named target before BH.

    Only exclude a target in the same measurement space as the candidates.
    A gene and an ssGSEA set may share a name and remain a valid comparison.
    """
    _check_method(method)
    _check_ids(frame.columns, y.index)
    if block_size is None:
        block_size = scan_block_size(len(y))
    if block_size < 1:
        raise ValueError("block_size must be positive.")

    positions = frame.columns.get_indexer(y.index)
    target = y.to_numpy(dtype=float, na_value=np.nan)
    selected = (positions >= 0) & np.isfinite(target)
    positions, target = positions[selected], target[selected]
    ranked_y = stats.rankdata(target) if method == "Spearman" else None
    n = np.zeros(len(frame), dtype=int)
    r, p = np.full(len(frame), np.nan), np.full(len(frame), np.nan)
    # Split the block containing the target instead of copying a large matrix
    # with frame.drop(). Result arrays stay in original row coordinates.
    spans = [(0, len(frame))]
    if exclude is not None:
        if not frame.index.is_unique or exclude not in frame.index:
            raise ValueError("The excluded target must identify a unique candidate.")
        pos = frame.index.get_loc(exclude)
        spans = [(0, pos), (pos + 1, len(frame))]
    blocks = (slice(i, min(i + block_size, end))
              for begin, end in spans for i in range(begin, end, block_size))
    for block in blocks:
        start = block.start
        # Slice rows first so reordered samples never copy the entire cohort.
        values = frame.iloc[block].iloc[:, positions].to_numpy()
        if values.dtype.hasobject:
            values = np.where(pd.isna(values), np.nan, values)
        x = np.ascontiguousarray(values, dtype=float)
        finite = np.isfinite(x)
        n[block] = finite.sum(axis=1)
        complete = n[block] == len(target)
        if complete.all():
            r[block], p[block] = _scan_rows(x, target, method, ranked_y)
            continue
        if complete.any():
            ids = np.flatnonzero(complete)
            r[start + ids], p[start + ids] = _scan_rows(x[ids], target, method, ranked_y)
        # Missing X values change the ranks on both axes. Group identical
        # masks within the block to reuse the reranked Y without retaining X.
        masks = {}
        for i in np.flatnonzero(~complete & (n[block] >= 2)):
            masks.setdefault(np.packbits(finite[i]).tobytes(), []).append(i)
        for rows in masks.values():
            keep = finite[rows[0]]
            ids = start + np.asarray(rows)
            r[ids], p[ids] = _scan_rows(x[np.ix_(rows, keep)], target[keep], method)
    index = frame.index
    if exclude is not None:
        keep = index != exclude
        n, r, p, index = n[keep], r[keep], p[keep], index[keep]
    invalid = ~np.isfinite(r) | ~np.isfinite(p)
    r[invalid] = p[invalid] = np.nan
    return pd.DataFrame({
        "N": n, "Correlation": r, "P_Value": p, "P_Value_FDR": _adjust(p),
    }, index=index)


def _group_u_tests(sorted_groups, sizes, first, second):
    """Evaluate every U by counting smaller and equal observations in each group."""
    if not len(first):
        return np.array([]), np.array([])
    pooled = np.concatenate(sorted_groups)
    starts = np.cumsum(sizes) - sizes
    u = np.empty((len(sizes), len(sizes)))
    cross = np.empty_like(u)
    for j, ordered in enumerate(sorted_groups):
        lower = np.searchsorted(ordered, pooled, side="left")
        upper = np.searchsorted(ordered, pooled, side="right")
        u[:, j] = np.add.reduceat(lower + upper, starts) / 2
        # For tie counts a and b at each distinct value, sum a*b² by group.
        cross[:, j] = np.add.reduceat((upper - lower) ** 2, starts)

    # Expand sum((a+b)³ - (a+b)) without sorting each pair's pooled sample.
    within = cross.diagonal() - sizes
    ties = within[first] + within[second] + 3 * (cross[first, second] + cross[second, first])
    u = u[first, second]
    n1, n2 = sizes[first], sizes[second]
    n = n1 + n2
    sd = np.sqrt(n1 * n2 / 12 * (n + 1 - ties / (n * (n - 1))))
    distance = np.maximum(0, np.abs(u - n1 * n2 / 2) - 0.5)
    with np.errstate(divide="ignore", invalid="ignore"):
        p = 2 * ndtr(-distance / sd)

    # Preserve SciPy's exact small-sample distribution and its treatment of
    # zero-variance pairs. A tied pair must never affect another's auto choice.
    exact = (np.minimum(n1, n2) <= 8) & (ties == 0)
    batches = {}
    for k in np.flatnonzero(exact | (sd == 0)):
        batches.setdefault((n1[k], n2[k], exact[k]), []).append(k)
    for (size_a, size_b, _), batch in batches.items():
        # Bound temporary copies when a large group occurs in many pairs.
        limit = scan_block_size(size_a + size_b)
        for start in range(0, len(batch), limit):
            rows = batch[start:start + limit]
            a = [sorted_groups[i] for i in first[rows]]
            b = [sorted_groups[j] for j in second[rows]]
            p[rows] = stats.mannwhitneyu(a, b, alternative="two-sided", axis=1).pvalue
    return u, p


def group_comparisons(values: pd.Series, labels: pd.Series) -> pd.DataFrame:
    """Two-sided Mann–Whitney tests for one axis, U for the first sorted label."""
    _check_ids(values.index, labels.index)
    labels = labels.astype("string").reindex(values.index)
    numbers = values.to_numpy(dtype=float, na_value=np.nan)
    valid = labels.notna().to_numpy() & np.isfinite(numbers)
    groups = {}
    for name, value in zip(labels[valid], numbers[valid], strict=True):
        groups.setdefault(name, []).append(value)
    names = np.array(sorted(groups), dtype=object)
    samples = [np.sort(groups[name]) for name in names]
    sizes = np.array([len(sample) for sample in samples], dtype=int)
    medians = np.array([np.median(sample) for sample in samples])
    first, second = np.triu_indices(len(groups), 1)
    u, p = _group_u_tests(samples, sizes, first, second)
    return pd.DataFrame({
        "Group_1": names[first], "Group_2": names[second], "N_1": sizes[first], "N_2": sizes[second],
        "Median_1": medians[first], "Median_2": medians[second], "U": u,
        "P_Value": p, "P_Value_FDR": _adjust(p),
    })
