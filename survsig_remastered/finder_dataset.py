"""Dataset-derived gene selection for Gene Set Finder."""

import numpy as np
import pandas as pd
import streamlit as st
from sklearn.decomposition import NMF, PCA, FactorAnalysis, FastICA, TruncatedSVD
from sklearn.preprocessing import StandardScaler
from streamlit.delta_generator import DeltaGenerator

from .cohort import CohortData
from .finder_core import SD as _STD
from .large_data import gene_limit

_METHODS = ("PCA", "ICA", "FA", "SVD", _STD, "NMF")
_METHOD_PREFERENCE = "dataset_finder_method_preference"
_MODELS = {
    "PCA": PCA,
    "ICA": FastICA,
    "FA": FactorAnalysis,
    "SVD": TruncatedSVD,
    "NMF": NMF,
}
_RANKING_METHODS = ("Sum Square", "Average Absolute", "Max Absolute", "Variance")
_COHORT_DEFAULTS = {
    # Method, components, variance percentile, genes, ranking
    "George-SCLC": ("SVD", 1, 95.0, 2000, "Average Absolute"),
    "Anish-SCLC": ("SVD", 2, 97.5, 2000, "Average Absolute"),
    "Jiang-SCLC": ("ICA", 3, 90.0, 1000, "Average Absolute"),
    "George-LCNEC": ("ICA", 3, 75.0, 1000, "Sum Square"),
    "Fernandez-Carcinoid": ("SVD", 1, 95.0, 2000, "Average Absolute"),
    "Alcala-Carcinoid": ("SVD", 1, 50.0, 1500, "Average Absolute"),
    "Liu-SCLC": ("SVD", 1, 95.0, 2000, "Average Absolute"),
    "Rousseaux-Mixed(non-NE)": (_STD, 1, 95.0, 500, "Average Absolute"),
    "TCGA": ("SVD", 2, 95.0, 2000, "Average Absolute"),
}


def _numeric_array(expression: pd.DataFrame) -> np.ndarray:
    values = expression.to_numpy(copy=False)
    if not np.issubdtype(values.dtype, np.number):
        values = expression.to_numpy(dtype=float, copy=False, na_value=np.nan)
    return values


def _block_size(expression: pd.DataFrame) -> int:
    return max(1, (8 * 1024**2) // (8 * max(1, expression.shape[1])))


def _blocks(frame, genes, samples):
    rows = None if genes.equals(frame.index) else frame.index.get_indexer(genes)
    cols = None if samples.equals(frame.columns) else frame.columns.get_indexer(samples)
    if (rows is not None and (rows < 0).any()) or (cols is not None and (cols < 0).any()):
        raise ValueError("The expression axes have changed.")
    step = _block_size(frame)
    for start in range(0, len(genes), step):
        span = slice(start, start + step)
        block = frame.iloc[span if rows is None else rows[span]]
        yield span, _numeric_array(block if cols is None else block.iloc[:, cols])


def _variation(frame, genes, samples, method):
    """Population SD or unscaled MAD on the original expression scale."""
    scores = []
    for _, values in _blocks(frame, genes, samples):
        finite = np.isfinite(values)
        complete = finite.all()
        if not complete:
            values = np.where(finite, values, np.nan)
        if method == _STD:
            statistic = np.std if complete else np.nanstd
            scores.append(statistic(values, axis=1))
        else:
            median = np.median if complete else np.nanmedian
            center = median(values, axis=1, keepdims=True)
            scores.append(median(np.abs(values - center), axis=1))
    return pd.Series(np.concatenate(scores) if scores else [], index=genes, name=method)


def _measurement_stats(frame, genes, samples, *, variance):
    """Count both axes and optionally compute per-gene variance in the same scan."""
    counts = np.empty(len(genes), dtype=np.int64)
    coverage = np.zeros(len(samples), dtype=np.int64)
    parts = []
    for span, values in _blocks(frame, genes, samples):
        present = np.isfinite(values)
        counts[span] = present.sum(axis=1)
        coverage += present.sum(axis=0)
        if not variance:
            continue
        if not present.all():
            values = np.where(present, values, np.nan)
        # Match the existing pandas ddof=1 reduction, including float32 inputs.
        parts.append(pd.DataFrame(values, copy=False).var(axis=1, ddof=1).to_numpy())
    if not variance:
        return counts, coverage, None
    # Promoting float32 to float64 here can change who passes a strict percentile.
    variances = np.concatenate(parts) if parts else np.array([])
    variances[(counts < 2) | ~np.isfinite(variances)] = np.nan
    return counts, coverage, pd.Series(variances, index=genes)


def _finite_counts(frame):
    counts, coverage, _ = _measurement_stats(frame, frame.index, frame.columns, variance=False)
    return counts, coverage


def _variance_threshold(values, percentile):
    finite = values[np.isfinite(values)]
    return float(np.percentile(finite.to_numpy(), percentile)) if len(finite) else np.nan


def _rankable_axis(expression: pd.DataFrame, counts=None) -> tuple[pd.Index, pd.Index]:
    """Legacy policy drops unmeasured genes, then incomplete samples."""
    genes, samples = _finite_counts(expression) if counts is None else counts
    measured = genes > 0
    complete = (samples > 0) & (samples == measured.sum())
    return expression.index[measured], expression.columns[complete]


def _dataset_loadings(
    expression: pd.DataFrame,
    method: str,
    components: int,
    seed: int,
    *,
    axes: tuple[pd.Index, pd.Index] | None = None,
) -> pd.DataFrame:
    genes, samples = _rankable_axis(expression) if axes is None else axes
    if method == _STD:
        return _variation(expression, genes, samples, method).to_frame()
    if not genes.equals(expression.index):
        expression = expression.loc[genes]
    if not samples.equals(expression.columns):
        expression = expression.loc[:, samples]
    values = _numeric_array(expression)

    scaled = StandardScaler().fit_transform(values.T)
    if method == "NMF" and scaled.min() < 0:
        scaled -= scaled.min()
    model = _MODELS[method](n_components=components, random_state=seed)
    model.fit(scaled)
    return pd.DataFrame(model.components_.T, index=genes)


def _rank_loadings(loadings: pd.DataFrame, ranking: str) -> pd.Series:
    if ranking == "Sum Square":
        scores = (loadings ** 2).sum(axis=1)
    elif ranking == "Average Absolute":
        scores = loadings.abs().mean(axis=1)
    elif ranking == "Variance":
        scores = loadings.var(axis=1)
    else:
        scores = loadings.abs().max(axis=1)
    return scores.sort_values(ascending=False)


def select_ranked_genes(
    ranked: pd.Index,
    target_expression: pd.DataFrame,
    variance_percentile: float | None = None,
) -> pd.Index:
    """Project the reference result to the active expression matrix."""
    genes = target_expression.index[target_expression.index.isin(ranked)]
    if variance_percentile is None or genes.empty:
        return genes
    _, _, variance = _measurement_stats(
        target_expression, genes, target_expression.columns, variance=True
    )
    threshold = _variance_threshold(variance, variance_percentile)
    return genes[variance > threshold]


def _bounded_default(key: str, maximum: int, default: int) -> int:
    value = st.session_state.get(key)
    if value is not None and not 1 <= value <= maximum:
        del st.session_state[key]
        return min(max(value, 1), maximum)
    return min(default, maximum)


def _selector(
    label: str, key: str, options: tuple[str, ...], default: str, *, help: str
) -> str:
    if key in st.session_state and st.session_state[key] not in options:
        del st.session_state[key]
    return st.selectbox(label, options, index=options.index(default), key=key, help=help)


def render_dataset_finder(
    source: CohortData,
    target_expression: pd.DataFrame,
    settings: DeltaGenerator,
) -> tuple[pd.Index, str] | None:
    """Compatibility panel for callers of the legacy, complete-sample interface."""
    genes, samples = _rankable_axis(source.expression)
    if genes.empty or len(samples) < 2:
        settings.info("Gene selection needs at least one usable gene and two complete samples.")
        return None

    method, components, percentile, requested, ranking = _COHORT_DEFAULTS[source.cohort]
    count = min(len(genes), gene_limit(target_expression.shape[1]))
    if requested > count:
        requested = max(1, count // 2)
    multiple_genes = len(genes) > 1
    settings.caption(
        f"{len(samples):,} of {source.expression.shape[1]:,} reference samples have "
        f"complete expression values for {len(genes):,} eligible genes."
    )
    with settings.form("dataset_finder_settings", border=False):
        method_label = ":blue[Choose the ] :red[Feature Selector Method]"
        if multiple_genes:
            preferred = st.session_state.get(_METHOD_PREFERENCE)
            method = _selector(
                method_label, "feat_selector_meth2", _METHODS,
                preferred if preferred in _METHODS else method,
                help="Rank genes by variation across reference samples or by component loadings.",
            )
        else:
            method = st.selectbox(
                method_label, (_STD,), key="dataset_finder_single_gene_method",
                disabled=True,
            )
        seed, variance_percentile = 42, None
        if method == _STD:
            components, ranking = 1, "Max Absolute"
            default = _bounded_default("num_com_ni_std", count, requested)
            requested = st.number_input(
                ":blue[Number of ] :red[Most Variable Genes]", min_value=1,
                max_value=count, value=default,
                key="num_com_ni_std",
            ) or default
        else:
            maximum = min(len(samples), len(genes), 50)
            components = st.slider(
                ":blue[Select the ] :red[Number of Components]", min_value=1,
                max_value=maximum,
                value=_bounded_default("pca_compo_slider2", maximum, components),
                key="pca_compo_slider2",
                help="The maximum depends on the number of eligible genes and samples.",
            )
            seed = st.number_input(
                ":blue[Set the ] :red[Random State ] :blue[of Your Work]", min_value=1,
                max_value=2**32 - 1, value=42, key="random_state_gene_sign2",
            ) or 42
            ranking = _selector(
                ":blue[Choose a ] :red[Ranking Method]", "rank_method2",
                _RANKING_METHODS if components > 1 else ("Max Absolute",),
                ranking if components > 1 else "Max Absolute",
                help="Choose how to combine a gene’s loadings across components.",
            )
            default = _bounded_default("num_com_ni2", count, requested)
            requested = st.number_input(
                ":blue[Number of ] :red[Chosen Genes]", min_value=1,
                max_value=count, value=default,
                key="num_com_ni2",
            ) or default
            if st.toggle(":blue[Use ] :red[Variance Ranking]", value=True, key="var_chb2"):
                st.caption("Variance filtering uses the active dataset.")
                variance_percentile = st.number_input(
                    ":blue[Choose ] :red[Variance Percentile]", min_value=0.01,
                    max_value=99.9, value=percentile, step=0.01, key="var_percentile2",
                ) or percentile
        submitted = st.form_submit_button("Apply Finder Settings", key="apply_dataset_finder")
    if submitted and multiple_genes:
        st.session_state[_METHOD_PREFERENCE] = method

    loadings = _dataset_loadings(source.expression, method, components, seed, axes=(genes, samples))
    ranked = _rank_loadings(loadings, ranking).head(requested).index
    selected = ranked
    if variance_percentile is not None:
        missing = int((~ranked.isin(target_expression.index)).sum())
        if missing:
            settings.caption(
                f"The active dataset lacks {missing:,} of {len(ranked):,} ranked "
                "reference genes before variance filtering."
            )
        selected = select_ranked_genes(ranked, target_expression, variance_percentile)
    summary = [
        f"Complete reference samples: {len(samples)}",
        f"Analysis method: {method}",
        f"Number of Chosen Genes: {requested}",
    ]
    if method != _STD:
        summary.extend((
            f"Number of components: {components}",
            f"Random State: {seed}",
            f"Ranking Method: {ranking}",
            f"Use Variance Filtering: {variance_percentile is not None}",
        ))
    if variance_percentile is not None:
        summary.append(f"Variance Percentile: {variance_percentile}")
    return selected, "\n".join(summary) + "\n"
