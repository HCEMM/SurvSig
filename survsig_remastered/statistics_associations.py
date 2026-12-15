"""Clinical associations with fixed sample clusters and variable-wise exclusions.

Overview and detail are independent to keep pairwise work off the initial load.
All data are indexed by sample ID. The labels determine the sample universe.
"""
from __future__ import annotations

from collections.abc import Callable
from dataclasses import dataclass
from functools import partial
from itertools import combinations

import numpy as np
import pandas as pd
from scipy import stats

_RESULT_COLUMNS = [
    "Test", "Statistic", "Effect", "Effect size", "Lower 95% CI", "Upper 95% CI",
    "p", "BH p", "Resamples", "Seed", "Note",
]


@dataclass(frozen=True)
class AssociationDetail:
    counts: pd.DataFrame
    expected: pd.DataFrame
    residuals: pd.DataFrame
    pairwise: pd.DataFrame
    matrices: dict[str, pd.DataFrame]


def _pairwise_matrices(names: pd.Index, pairs: pd.DataFrame) -> dict[str, pd.DataFrame]:
    """Original lower triangle, with explicit skipped tests and no artificial zeros."""
    matrices = {}
    # Each record follows combinations(range(n), 2), with A in columns and B in rows.
    a, b = np.triu_indices(len(names), k=1)
    for column in ("p", "BH p"):
        values = np.full((len(names), len(names)), "", dtype=object)
        values[b, a] = pairs[column].astype("string").fillna("NA").to_numpy()
        matrices[column] = pd.DataFrame(values, index=names, columns=names)
    return matrices


@dataclass(frozen=True)
class _Clusters:
    codes: np.ndarray
    names: pd.Index
    sizes: np.ndarray


def _clusters(labels: pd.Series) -> _Clusters:
    if not labels.index.is_unique:
        raise ValueError("Cluster sample IDs must be unique.")
    if labels.isna().any():
        raise ValueError("Only samples with assigned clusters can be analysed.")
    if isinstance(labels.dtype, pd.CategoricalDtype) and labels.cat.ordered:
        labels = labels.cat.remove_unused_categories()
        codes = labels.cat.codes.to_numpy(dtype=np.intp)
        names = labels.cat.categories
    else:
        codes, names = pd.factorize(labels, sort=False)
    field = labels.attrs.get("sample_annotation") or "Cluster"
    return _Clusters(codes, pd.Index(names.astype(str), name=field), np.bincount(codes))


def _prepare(values: pd.Series, clusters: _Clusters) -> list[np.ndarray] | pd.DataFrame:
    """Return one sorted numeric vector per group or a dense count table."""
    k = len(clusters.names)
    if pd.api.types.is_numeric_dtype(values) and not pd.api.types.is_bool_dtype(values):
        x = values.to_numpy(dtype=float, na_value=np.nan)
        valid = np.isfinite(x)
        group = clusters.codes[valid]
        x = x[valid]
        by_group = x[np.lexsort((x, group))]
        ends = np.cumsum(np.bincount(group, minlength=k))
        return np.split(by_group, ends[:-1]) if k else []
    levels, names = pd.factorize(values.astype("string"), sort=False)
    valid = levels >= 0
    m = len(names)
    counts = np.bincount(clusters.codes[valid] * m + levels[valid], minlength=k * m)
    return pd.DataFrame(counts.reshape(k, m), index=clusters.names, columns=names)


def _results(records: list[dict], keys: list[str]) -> pd.DataFrame:
    """One BH family per call, retaining untestable rows as NA."""
    frame = pd.DataFrame.from_records(records, columns=keys + _RESULT_COLUMNS)
    valid = frame.p.notna()
    if valid.any():
        frame.loc[valid, "BH p"] = stats.false_discovery_control(frame.loc[valid, "p"].to_numpy())
    return frame


def _skip(reason: str) -> dict:
    return {"Test": "Not tested", "Note": reason}


def _categorical(counts: np.ndarray, yates: bool, resamples: int, seed: int) -> dict:
    counts = counts[counts.any(axis=1)]
    counts = counts[:, counts.any(axis=0)]
    rows, cols = counts.shape
    if rows < 2:
        return _skip("Fewer than two clusters with observations.")
    if cols < 2:
        return _skip("Only one observed category.")
    expected = stats.contingency.expected_freq(counts)
    chi2 = np.sum(np.square(counts - expected) / expected)
    v = np.sqrt(chi2 / (counts.sum() * min(rows - 1, cols - 1)))
    result = {"Effect": "Cramér’s V", "Effect size": v, "Note": ""}
    if expected.min() < 5:
        if rows == cols == 2:
            p = stats.fisher_exact(counts, alternative="two-sided").pvalue
            return {**result, "Test": "Fisher exact (two-sided)", "p": p}
        # Bound each block by its cell count as well as by its table count.
        method = stats.MonteCarloMethod(
            n_resamples=resamples, batch=max(1, min(1024, 65536 // counts.size)),
            rng=np.random.default_rng(seed),
        )
        test = stats.chi2_contingency(counts, correction=False, method=method)
        return {**result, "Test": "Monte Carlo Pearson χ²", "Statistic": chi2,
                "p": test.pvalue, "Resamples": resamples, "Seed": seed}
    if yates and rows == cols == 2:
        test = stats.chi2_contingency(counts, correction=True)
        return {**result, "Test": "Pearson χ² (Yates)", "Statistic": test.statistic, "p": test.pvalue}
    return {**result, "Test": "Pearson χ²", "Statistic": chi2,
            "p": stats.chi2.sf(chi2, (rows - 1) * (cols - 1))}


def _residuals(counts: pd.DataFrame) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Adjusted Pearson residuals. Zero marginal variance is undefined."""
    if counts.empty:
        return counts.copy(), counts.copy()
    observed = counts.to_numpy()
    rows = observed.sum(axis=1, keepdims=True)
    cols = observed.sum(axis=0, keepdims=True)
    n = rows.sum()
    expected = rows * cols / n
    variance = expected * (1 - rows / n) * (1 - cols / n)
    residuals = np.divide(observed - expected, np.sqrt(variance),
                          out=np.full_like(expected, np.nan), where=variance > 0)
    return (pd.DataFrame(expected, index=counts.index, columns=counts.columns),
            pd.DataFrame(residuals, index=counts.index, columns=counts.columns))


def _placements(x: np.ndarray, y: np.ndarray) -> np.ndarray:
    """For each x, fraction of the sorted y below it plus half the ties."""
    return (np.searchsorted(y, x, side="left") + np.searchsorted(y, x, side="right")) / (2 * len(y))


def _rank_effect(a: np.ndarray, b: np.ndarray) -> dict:
    """Rank-biserial correlation and approximate 95% CI, positive when A is larger.

    Transform the probabilistic index and its Welch-Satterthwaite t interval
    as in statsmodels.rank_compare_2indep. Sorted groups avoid repeated ranking.
    """
    x = _placements(a, b)
    r = 2 * x.mean() - 1
    effect = {"Effect": "Rank-biserial r", "Effect size": r, "Note": ""}
    unavailable = "CI unavailable for a singleton group or zero placement variance."
    if min(len(a), len(b)) < 2:
        return {**effect, "Note": unavailable}
    va = x.var(ddof=1) / len(a)
    vb = _placements(b, a).var(ddof=1) / len(b)
    if va + vb == 0:
        return {**effect, "Note": unavailable}
    df = (va + vb)**2 / (va**2 / (len(a) - 1) + vb**2 / (len(b) - 1))
    half_width = 2 * stats.t.ppf(.975, df) * np.sqrt(va + vb)
    return {**effect, "Lower 95% CI": max(-1., r - half_width), "Upper 95% CI": min(1., r + half_width)}


def _mann_whitney(a: np.ndarray, b: np.ndarray) -> dict:
    # Avoid the exact distribution's large workspace for extremely unbalanced groups.
    method = "auto" if len(a) * len(b) <= 4096 else "asymptotic"
    test = stats.mannwhitneyu(a, b, alternative="two-sided", method=method)
    return {**_rank_effect(a, b), "Test": "Mann–Whitney U", "Statistic": test.statistic, "p": test.pvalue}


def _continuous(groups: list[np.ndarray], names: pd.Index) -> dict:
    active = [i for i, group in enumerate(groups) if len(group)]
    if len(active) < 2:
        return _skip("Fewer than two clusters with observations.")
    samples = [groups[i] for i in active]
    if min(x[0] for x in samples) == max(x[-1] for x in samples):
        return _skip("All observed values are identical.")
    if len(active) == 2:
        result = _mann_whitney(*samples)
        direction = f"Positive r means higher values in {names[active[0]]} than in {names[active[1]]}."
        result["Note"] = f"{direction} {result['Note']}".strip()
        return result
    test = stats.kruskal(*samples)
    n = sum(map(len, samples))
    note = "Small groups may limit the χ² approximation." if min(map(len, samples)) < 5 else ""
    return {"Test": "Kruskal–Wallis H", "Statistic": test.statistic, "p": test.pvalue,
            "Effect": "Rank ε²", "Effect size": test.statistic / (n - 1), "Note": note}


def _continuous_pairs(groups: list[np.ndarray], names: pd.Index) -> list[dict]:
    sizes = np.array(list(map(len, groups)))
    dunn = np.count_nonzero(sizes) > 2
    if dunn:
        ranks = stats.rankdata(np.concatenate(groups))
        # Sample variance of the pooled midranks includes the Dunn tie correction.
        variance = ranks.var(ddof=1)
        means = np.bincount(np.repeat(np.arange(len(groups)), sizes), weights=ranks,
                            minlength=len(groups)) / np.maximum(sizes, 1)
    pairs = []
    for i, j in combinations(range(len(groups)), 2):
        a, b = groups[i], groups[j]
        if not len(a) or not len(b):
            result = _skip("No observations in at least one cluster.")
        elif dunn and variance > 0:
            z = (means[i] - means[j]) / np.sqrt(variance * (1 / len(a) + 1 / len(b)))
            result = {**_rank_effect(a, b), "Test": "Dunn z", "Statistic": z, "p": 2 * stats.norm.sf(abs(z))}
        elif a[0] == a[-1] == b[0] == b[-1]:
            result = _skip("All observed values are identical.")
        else:
            result = _mann_whitney(a, b)
        pairs.append({"A": names[i], "B": names[j], "N A": len(a), "N B": len(b), **result})
    return pairs


def _proportion(n: int, total: int) -> str:
    return f"{n}/{total} ({100 * n / total:.1f}%)" if total else "0/0 (NA)"


def _median_iqr(x: np.ndarray) -> str:
    if not len(x):
        return "NA"
    q1, median, q3 = np.percentile(x, [25, 50, 75])
    return f"{median:.4g} [{q1:.4g}, {q3:.4g}]"


_FieldResult = tuple[dict, list[list]]
_Memo = Callable[[str, Callable[[], _FieldResult]], _FieldResult]


def _field_result(field, values, clusters, totals, yates, resamples, seed) -> _FieldResult:
    data = _prepare(values, clusters)
    rows = []
    if isinstance(data, pd.DataFrame):
        kind = "Categorical"
        counts = data.to_numpy()
        valid = np.r_[counts.sum(), counts.sum(axis=1)]
        result = _categorical(counts, yates, resamples, seed)
        for level, row in zip(data.columns, counts.T):
            numbers = np.r_[row.sum(), row]
            rows.append([field, level, *map(_proportion, numbers, valid)])
    else:
        kind = "Continuous"
        sizes = list(map(len, data))
        valid = np.array([sum(sizes), *sizes])
        result = _continuous(data, clusters.names)
        overall = _median_iqr(np.concatenate(data)) if data else "NA"
        rows.append([field, "Median [Q1, Q3]", overall, *map(_median_iqr, data)])
    rows.append([field, "Missing", *map(_proportion, totals - valid, totals)])
    return {"Variable": field, "Type": kind, "N": valid[0], "Missing": totals[0] - valid[0], **result}, rows


def association_overview(
    features: pd.DataFrame, labels: pd.Series, *, yates: bool = False,
    resamples: int = 9999, seed: int = 42, memo: _Memo | None = None,
) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Global tests and Table 1. Numeric columns other than booleans are continuous.

    The optional memo(field, compute) must key by the values, clusters and test
    settings. It stores raw field results only. BH always uses the current set.
    """
    if not features.index.is_unique or not features.columns.is_unique:
        raise ValueError("Feature sample IDs and variable names must be unique.")
    clusters = _clusters(labels)
    totals = np.r_[len(labels), clusters.sizes]
    table = [["Samples", "n", *map(str, totals)]]
    records, first_rows = [], []
    aligned = features if features.index.equals(labels.index) else features.reindex(labels.index)
    for field, values in aligned.items():
        compute = partial(_field_result, field, values, clusters, totals, yates, resamples, seed)
        record, rows = memo(field, compute) if memo else compute()
        records.append(record)
        first_rows.append(len(table))
        table.extend(rows)
    overview = _results(records, ["Variable", "Type", "N", "Missing"])
    summary = pd.DataFrame(table, columns=["Variable", "Level", "Overall", *clusters.names])
    for column in ("p", "BH p"):
        summary[column] = pd.Series(overview[column].to_numpy(dtype=float), index=first_rows)
    return overview, summary


def association_detail(
    values: pd.Series, labels: pd.Series, *, yates: bool = False,
    resamples: int = 9999, seed: int = 42,
) -> AssociationDetail:
    """Detailed plots and pairwise tests for one variable with their own BH family."""
    if not values.index.is_unique:
        raise ValueError("Feature sample IDs must be unique.")
    clusters = _clusters(labels)
    names = clusters.names
    data = _prepare(values.reindex(labels.index), clusters)
    if isinstance(data, pd.DataFrame):
        counts = data
        expected, residuals = _residuals(counts)
        observed = counts.to_numpy()
        sizes = observed.sum(axis=1)
        pairs = [
            {"A": names[i], "B": names[j], "N A": sizes[i], "N B": sizes[j],
             **_categorical(observed[[i, j]], yates, resamples, seed)}
            for i, j in combinations(range(len(names)), 2)
        ]
    else:
        counts, expected, residuals = pd.DataFrame(), pd.DataFrame(), pd.DataFrame()
        pairs = _continuous_pairs(data, names)
    results = _results(pairs, ["A", "B", "N A", "N B"])
    return AssociationDetail(counts, expected, residuals, results, _pairwise_matrices(names, results))
