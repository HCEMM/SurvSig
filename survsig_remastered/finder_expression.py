"""Reference expression rankings and exact projection of either Finder result."""

import warnings
from dataclasses import replace

import numpy as np
import pandas as pd
from sklearn.exceptions import ConvergenceWarning

from .cohort import CohortData
from .finder_core import MAD, SD, FinderCache, FinderOptions, FinderResult, fingerprint, score_selection
from .finder_dataset import (
    _MODELS,
    _RANKING_METHODS,
    _dataset_loadings,
    _finite_counts,
    _measurement_stats,
    _rank_loadings,
    _rankable_axis,
    _variance_threshold,
    _variation,
)
from .large_data import MAX_GENES


def _counts(source, cache, key):
    return cache.get_or_compute(
        (key, "expression counts") if key else None, lambda: _finite_counts(source.expression)
    )


def _axes(frame, counts, legacy, variation):
    if legacy:
        genes, samples = _rankable_axis(frame, counts)
        return (genes[:0] if variation and len(samples) < 2 else genes), samples
    gene_n, sample_n = counts
    samples = frame.columns[sample_n > 0]
    keep = gene_n >= 2 if variation else (gene_n > 0) & (gene_n == len(samples))
    return frame.index[keep], samples


def expression_axes(
    source: CohortData, legacy: bool, cache: FinderCache, source_key: bytes | None,
) -> tuple[pd.Index, pd.Index]:
    """Usable genes and samples for rectangular component inputs."""
    return _axes(source.expression, _counts(source, cache, source_key), legacy, False)


def variation_axes(
    source: CohortData, legacy: bool, cache: FinderCache, source_key: bytes | None,
) -> tuple[pd.Index, pd.Index]:
    """SD and MAD need two finite measurements for each eligible gene."""
    return _axes(source.expression, _counts(source, cache, source_key), legacy, True)


def _fit(frame, axes, options):
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always", ConvergenceWarning)
        try:
            loadings = _dataset_loadings(
                frame, options.method, options.components, options.seed, axes=axes
            )
        except (ValueError, np.linalg.LinAlgError, FloatingPointError) as exc:
            raise ValueError(
                f"{options.method} could not fit these genes. Try fewer components or Standard Deviation. "
                f"Estimator message: {exc}"
            ) from exc
    notes = tuple(
        f"{options.method} did not converge. {item.message}" for item in caught
        if issubclass(item.category, ConvergenceWarning)
    )
    if not np.isfinite(loadings.to_numpy()).all():
        raise ValueError(f"{options.method} produced non-finite loadings. Try Standard Deviation.")
    return loadings, notes


def _ranked_scores(frame, axes, options, cache, key):
    method = options.method
    base = (key, "expression", options.legacy, method)
    if method in (SD, MAD):
        scores = cache.get_or_compute(
            base if key else None, lambda: _variation(frame, *axes, method).sort_values(ascending=False)
        )
        return scores, ()
    base += (options.components, options.seed)
    ranking = "Max Absolute" if options.components == 1 else options.ranking
    if ranking not in _RANKING_METHODS:
        raise ValueError("Choose a valid component ranking method.")

    def rank():
        loadings, notes = cache.get_or_compute(base if key else None, lambda: _fit(frame, axes, options))
        return _rank_loadings(loadings, ranking), notes

    return cache.get_or_compute((*base, ranking) if key else None, rank)


def _count_frame(counts):
    return pd.DataFrame(counts.items(), columns=["Stage", "Count"])


def expression_result(
    source: CohortData, options: FinderOptions, cache: FinderCache, source_key: bytes | None,
    *, max_genes: int = MAX_GENES,
) -> FinderResult:
    """Rank reference candidates without changing the source or using active values."""
    frame = source.expression
    variation = options.method in (SD, MAD)
    gene_n, sample_n = _counts(source, cache, source_key)
    genes, samples = _axes(frame, (gene_n, sample_n), options.legacy, variation)
    if not variation:
        if options.method not in _MODELS:
            raise ValueError("Choose an expression method.")
        if len(genes) < 2:
            raise ValueError("Components need two complete genes. Try Standard Deviation.")
        if not 1 <= options.components <= min(50, len(genes), len(samples)):
            raise ValueError("The component count exceeds the available dimensions.")
        if options.percentile is not None:
            if not 0.01 <= options.percentile <= 99.9:
                raise ValueError("Choose a variance percentile from 0.01 to 99.9.")
            if options.variance_source not in ("Active cohort", "Reference cohort"):
                raise ValueError("Choose a variance source.")
    if len(samples) < 2 or not len(genes):
        raise ValueError("Ranking needs at least one gene with two measured samples.")
    if not options.elbow and (options.count is None or not 1 <= options.count <= min(max_genes, len(genes))):
        raise ValueError("Choose a Top K within the eligible gene count and the output limit.")

    scores, notes = _ranked_scores(frame, (genes, samples), options, cache, source_key)
    ranked = scores[np.isfinite(scores)]
    selection = score_selection(ranked.to_numpy(dtype=float), options, max_genes, options.count or 0)
    chosen = ranked.index[:selection["Applied K"]]
    ordered = ranked.index.append(frame.index[~frame.index.isin(ranked.index)])
    raw = pd.Series(gene_n, index=frame.index).reindex(ordered).to_numpy()
    n = np.where(raw > 0, len(samples), 0) if options.legacy else raw
    ranks = pd.Series(np.arange(1, len(ranked) + 1), index=ranked.index, dtype="Int64")
    selected = ordered.isin(chosen)
    reason = np.select(
        [raw == 0, ~ordered.isin(genes), ~ordered.isin(ranked.index), ~selected],
        ["No reference measurements",
         "Fewer than two measurements" if variation else "Incomplete reference gene",
         "Non-finite score", "Outside Top K"],
        default="",
    )
    table = pd.DataFrame({
        "Gene": ordered, "Rank": ranks.reindex(ordered).array,
        "Score": ranked.reindex(ordered).to_numpy(), "N": n,
        "Top K": selected, "Selected": selected, "Reason": reason,
    })
    counts = {
        "Reference samples": len(sample_n),
        "Reference samples without measurements": int((sample_n == 0).sum()),
        "Partially measured reference samples": int(((sample_n > 0) & (sample_n < len(frame))).sum()),
        "Reference samples excluded by method": int((sample_n > 0).sum()) - len(samples),
        "Reference samples used": len(samples),
        "Candidate genes": len(frame),
        "Unmeasured reference genes": int((gene_n == 0).sum()),
        "Partially measured reference genes": int(((gene_n > 0) & (gene_n < len(sample_n))).sum()),
        "Genes excluded by method": int((gene_n > 0).sum()) - len(genes),
        "Eligible genes": len(genes), "Ranked genes": len(ranked), "Top K": len(chosen),
    }
    details = {key: counts[key] for key in ("Eligible genes", "Ranked genes", "Top K")}
    details.update(selection)
    if options.method == MAD:
        details["Zero MAD"] = int((ranked == 0).sum())
        if details["Zero MAD"]:
            notes += (f"{details['Zero MAD']:,} genes have a MAD of zero.",)
    result = FinderResult(table, chosen, samples, _count_frame(counts), details, notes)
    if not variation and options.percentile is not None and options.variance_source == "Reference cohort":
        n, _, variance = _measurements(frame, chosen, samples, True, cache, source_key)
        result = _filter_variance(result, n, variance, options)
    return result


def _measurements(frame, genes, samples, variance, cache, key):
    stats_key = (
        key, "measurements", variance, fingerprint(tuple(genes), tuple(samples))
    ) if key else None
    return cache.get_or_compute(
        stats_key, lambda: _measurement_stats(frame, genes, samples, variance=variance)
    )


def _filter_variance(result, n, variance, options):
    genes = result.genes
    threshold = _variance_threshold(variance, options.percentile)
    ties = int((variance == threshold).sum())
    passed = genes[variance > threshold]
    table = result.table.copy()
    table["Variance"] = table["Gene"].map(variance)
    table["Variance N"] = table["Gene"].map(pd.Series(n, index=genes)).astype("Int64")
    rejected = table["Selected"] & ~table["Gene"].isin(passed)
    table.loc[rejected, "Reason"] = "At or below variance threshold"
    table.loc[rejected & table["Variance"].isna(), "Reason"] = "Insufficient finite variance data"
    table.loc[rejected, "Selected"] = False
    details = {
        **result.details, "Variance source": options.variance_source,
        "Variance threshold": threshold, "Variance ties": ties, "Passed variance": len(passed),
    }
    counts = _count_frame({
        "Finite variances": int(variance.notna().sum()),
        "Variance ties": ties, "Passed variance": len(passed),
    })
    notes = result.warnings
    if not len(passed):
        reason = (
            f"Threshold {threshold:.8g}, {ties:,} tied."
            if np.isfinite(threshold) else "No finite variances were available."
        )
        notes += (f"No genes passed the strict variance filter. {reason} Try turning off the filter.",)
    return replace(
        result, table=table, genes=passed, details=details, warnings=notes,
        counts=pd.concat([result.counts, counts], ignore_index=True),
    )


def project_result(
    result: FinderResult, target: CohortData, options: FinderOptions, cache: FinderCache,
    target_key: bytes | None,
) -> FinderResult:
    """Apply the exact active intersection once. Never replace genes below the cutoff."""
    frame = target.expression
    table = result.table.copy()
    table["Reference selected"] = table["Selected"]
    table["Available"] = table["Gene"].isin(frame.index)
    missing = table["Selected"] & ~table["Available"]
    table.loc[missing, "Reason"] = "Absent from active cohort"
    table.loc[missing, "Selected"] = False
    found = frame.index[frame.index.isin(result.genes)]
    filter_active = (
        options.method in _MODELS and options.percentile is not None
        and options.variance_source == "Active cohort"
    )
    measured, coverage, variance = _measurements(
        frame, found, frame.columns, filter_active, cache, target_key
    )
    summary = {"Active samples": frame.shape[1], "Found in active cohort": len(found)}
    if len(found):
        summary.update({
            "Unmeasured active samples at intersection": int((coverage == 0).sum()),
            "Partially measured active samples at intersection": int(
                ((coverage > 0) & (coverage < len(found))).sum()
            ),
            "Unmeasured active genes at intersection": int((measured == 0).sum()),
            "Partially measured active genes at intersection": int(
                ((measured > 0) & (measured < frame.shape[1])).sum()
            ),
        })
    result = replace(
        result, table=table, genes=found,
        counts=pd.concat([result.counts, _count_frame(summary)], ignore_index=True),
        details={**result.details, "Found in active cohort": len(found)},
    )
    if filter_active:
        result = _filter_variance(result, measured, variance, options)
        table = result.table
    else:
        table["Active N"] = table["Gene"].map(pd.Series(measured, index=found)).astype("Int64")
        unmeasured = table["Selected"] & (table["Active N"] == 0)
        table.loc[unmeasured, "Reason"] = "No active measurements"
        table.loc[unmeasured, "Selected"] = False
        result = replace(result, genes=found[measured > 0])

    order = pd.Series(np.arange(1, len(result.genes) + 1), index=result.genes)
    table["Active order"] = table["Gene"].map(order).astype("Int64")
    sent = {"Sent": len(result.genes)}
    return replace(
        result, table=table, details={**result.details, **sent},
        counts=pd.concat([result.counts, _count_frame(sent)], ignore_index=True),
    )
