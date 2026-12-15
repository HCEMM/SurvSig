"""Visible Finder controls. Keep the two editing contexts independent of the applied report."""

from __future__ import annotations

import streamlit as st

from .finder_core import (
    ANN,
    BINNED,
    CLASSIFIERS,
    CLINICAL,
    CONTINUOUS,
    ELBOW,
    KRUSKAL,
    MAD,
    MANN,
    SD,
    FinderOptions,
)

EXPR = "gf:expr:"
CLIN = "gf:clin:"
POLICIES = ("Preserve samples", "Legacy complete samples")
P_METHODS = {"fdr_bh": "Benjamini–Hochberg (BH)", "fdr_by": "Benjamini–Yekutieli (BY)",
             "holm": "Holm", "bonferroni": "Bonferroni"}


def reset_options(prefix):
    for key in list(st.session_state):
        if key.startswith(prefix):
            st.session_state.pop(key)
    if prefix == EXPR:
        # Removing the key alone leaves an already mounted switch visually on.
        st.session_state[EXPR + "filter"] = False
    st.session_state.pop("_finder_applied", None)


def restore_options(prefix, snapshot):
    for key in list(st.session_state):
        if key.startswith(prefix) and key not in snapshot:
            st.session_state.pop(key)
    st.session_state.update(snapshot)


def _choice(panel, label, values, key, default=None, **kwargs):
    if key in st.session_state and st.session_state[key] not in values:
        st.session_state.pop(key)
    return panel.selectbox(
        label, values, index=values.index(default) if default in values else 0,
        key=key, persist_state="page", **kwargs,
    )


def _integer(panel, label, key, default, low, high, **kwargs):
    default = max(low, min(default, high))
    if (value := st.session_state.get(key)) is not None and not low <= value <= high:
        st.session_state.pop(key)
    return panel.number_input(label, low, high, default, key=key, required=True, persist_state="page", **kwargs)


def _seed(panel, prefix):
    return _integer(panel, "Random state", prefix + "seed", 42, 1, 2**32 - 1)


def _gene_number(primary, prefix, default, limit):
    mode = _choice(
        primary.cell(), "Gene number selection", ("Manual", ELBOW), prefix + "selection",
        help="Estimate where the full reference score curve flattens. Automatic selection uses the "
             f"elbow up to {limit:,} eligible genes. Choose Manual to set K and see the suggestion alongside it.",
    )
    if mode == ELBOW:
        return None, True
    count = _integer(primary.cell(), "Top genes (K)", prefix + "count", default, 1, limit,
                     help="Number retained from the reference ranking before filtering and transfer.")
    return count, False


def expression_controls(source, cache, source_key, *, legacy, cross_cohort, max_genes):
    from .finder_dataset import _COHORT_DEFAULTS, _RANKING_METHODS
    from .finder_expression import expression_axes, variation_axes

    default, components, percentile, requested, ranking = _COHORT_DEFAULTS[source.cohort]
    primary = st.grid(4, min_column_width=190)
    method = _choice(
        primary.cell(), "Selection method", ("PCA", "ICA", "FA", "SVD", SD, "NMF", MAD), EXPR + "method",
        SD if len(source.expression) == 1 else default,
        help="Rank component weights or use the standard deviation or median absolute deviation of expression.",
    )
    variation = method in (SD, MAD)
    axes = variation_axes if variation else expression_axes
    genes, samples = axes(source, legacy, cache, source_key)
    st.caption(f"{len(genes):,} eligible genes · {len(samples):,} of {source.expression.shape[1]:,} reference samples")
    if len(samples) < 2 or not len(genes) or (not variation and len(genes) < 2):
        st.info("Component methods need two complete genes and two samples. Try Standard Deviation or MAD."
                if not variation else "At least two measurements for one gene are needed.")
        return None
    limit = min(len(genes), max_genes)
    requested = requested if requested <= len(genes) else max(1, len(genes) // 2)
    if not variation:
        maximum = min(len(genes), len(samples), 50)
        components = _integer(primary.cell(), "Components", EXPR + "components", components, 1, maximum)
    count, elbow = _gene_number(primary, EXPR, requested, limit)
    if variation:
        st.caption("Median absolute deviation around the median, without rescaling." if method == MAD
                   else "Population standard deviation on the original expression scale.")
        return FinderOptions(method=method, legacy=legacy, count=count, elbow=elbow)
    advanced = st.expander("Advanced Finder settings")
    inputs = advanced.grid(3, min_column_width=190, vertical_alignment="top")
    if components == 1:
        ranking = _choice(inputs.cell(), "Ranking", ("Max Absolute",), EXPR + "single", disabled=True)
    else:
        ranking = _choice(inputs.cell(), "Ranking", _RANKING_METHODS, EXPR + "ranking", ranking)
    seed = _seed(inputs.cell(), EXPR)
    use = inputs.cell().toggle("Variance filter", value=False, key=EXPR + "filter", persist_state="page")
    variance_source = "Active cohort" if cross_cohort else "Reference cohort"
    if use:
        percentile = inputs.cell().number_input("Variance percentile", 0.01, 99.9, percentile, step=0.01,
                                                key=EXPR + "percentile", required=True, persist_state="page")
        if cross_cohort:
            variance_source = _choice(inputs.cell(), "Variance source", ("Active cohort", "Reference cohort"),
                                      EXPR + "variance_source")
        advanced.caption(f"{variance_source} · Keep genes with variance strictly above percentile {percentile:g}. "
                         "Ties at the threshold are excluded.")
    return FinderOptions(
        method=method, legacy=legacy, count=count, elbow=elbow, components=components, seed=seed, ranking=ranking,
        percentile=percentile if use else None, variance_source=variance_source,
    )


def _balance(advanced, n, genes):
    if not advanced.toggle("Balance groups", key=CLIN + "balance", persist_state="page",
                           help="Select representative samples down to the size of the smallest group."):
        return {}
    controls = advanced.grid(3, min_column_width=180)
    top = _integer(controls.cell(), "Variable genes for distances", CLIN + "balance_top", 5000, 1, min(10000, genes))
    pca = controls.cell().toggle("Use PCA", value=True, key=CLIN + "pca", persist_state="page")
    components = _integer(controls.cell(), "PCA components", CLIN + "components", 2, 1, min(n, top, 10)) if pca else None
    representative = _choice(controls.cell(), "Representative", ("Centroid", "Medoid"), CLIN + "representative",
                             help="The medoid minimizes the sum of Euclidean distances within the group.")
    distance = _choice(controls.cell(), "Distance to representative", ("Euclidean", "Pearson"), CLIN + "distance")
    if distance == "Pearson" and (components or top) <= 2:
        advanced.warning("Pearson distances in two dimensions produce many ties. Use more components or Euclidean.")
    reduce = controls.cell().toggle("Reduce genes by variance", key=CLIN + "reduce", persist_state="page")
    keep = _integer(controls.cell(), "Genes after reduction", CLIN + "keep", 5000, 1, min(20000, genes)) if reduce else None
    return {"balance": True, "balance_top": top, "balance_components": components,
            "representative": representative, "distance": distance, "keep_genes": keep}


def clinical_controls(source, *, legacy, max_genes):
    from .finder_stats import clinical_default, clinical_fields

    fields = clinical_fields(source)
    if not fields or source.expression.empty:
        st.info("Choose a reference with at least two groups of three samples each.")
        return None
    row = st.grid(2, min_column_width=245)
    field = _choice(row.cell(), "Clinical detail", list(fields), CLIN + "field", clinical_default(source, fields))
    counts = fields[field]
    levels = counts.index.tolist()
    key = CLIN + "groups:" + field
    if key in st.session_state and not set(st.session_state[key]).issubset(levels):
        st.session_state.pop(key)
    groups = tuple(row.cell().multiselect(
        "Clinical groups", levels, default=levels[:2], max_selections=8,
        format_func=lambda label: f"{label} ({counts[label]:,})", key=key, persist_state="page",
    ))
    if len(groups) < 2:
        st.info("Choose two to eight groups with at least three samples each.")
        return None
    if len(groups) == 2:
        st.caption(f"Group A · {groups[0]} ({counts[groups[0]]:,})     |     Group B · {groups[1]} ({counts[groups[1]]:,})")
    methods = CLINICAL if len(groups) == 2 else tuple(m for m in CLINICAL if m != MANN)
    primary = st.grid(3, min_column_width=215)
    method = _choice(
        primary.cell(), "Selection method", methods, CLIN + "method", ANN,
        format_func=lambda name: f"{name} (ANN)" if name == ANN else name,
    )
    if method in CLASSIFIERS:
        model, ranking = CLASSIFIERS[method]
        scale = "continuous expression" if ranking == CONTINUOUS else "ten equal-width bins per gene"
        st.caption(f"Apply ranks genes by training-set ANOVA F on {scale}, then fits {model} "
                   "on the top K genes. Predictions leave the ranking unchanged.")
    elif method in (CONTINUOUS, BINNED):
        st.caption("Rank by training-set F scores only. " + (
            "Continuous expression, as in ANN and Nearest Centroid." if method == CONTINUOUS else
            "Ten equal-width bins per gene, as in Naive Bayes."))
    elif method == KRUSKAL:
        st.caption("The overall test compares the selected groups. It does not identify which pairs differ.")
    advanced = st.expander("Advanced Finder settings")
    n = int(counts.loc[list(groups)].sum())
    available = len(source.expression)
    rank_test = method in (KRUSKAL, MANN)
    opts = {"method": method, "legacy": legacy, "field": field, "groups": groups}
    if rank_test:
        controls = advanced.grid(2, min_column_width=215)
        top = None
        scope = _choice(controls.cell(), "Testing scope", ("Top variable genes", "All eligible genes"),
                        CLIN + "scope:" + method, "All eligible genes" if method == MANN else "Top variable genes")
        if scope == "Top variable genes":
            top = _integer(controls.cell(), "Top variable genes", CLIN + "top", 5000, min(100, available),
                           min(10000, available))
            advanced.caption("Pre-screen by standard deviation across " + (
                "the complete labelled reference, including other groups." if method == KRUSKAL else
                "groups A and B only, before balancing."))
        else:
            advanced.caption(f"Up to {available:,} genes will be tested. Larger panels can take longer.")
        controls = advanced.grid(3, min_column_width=195)
        correction = _choice(controls.cell(), "P-value correction", tuple(P_METHODS), CLIN + "correction",
                             format_func=P_METHODS.get)
        alpha = _choice(controls.cell(), "Alpha", (0.001, 0.01, 0.05), CLIN + "alpha", 0.05)
        direction = _choice(controls.cell(), "Expression direction", ("Both", "Higher in A", "Higher in B"),
                            CLIN + "direction") if len(groups) == 2 else "Both"
        mode = _choice(advanced, "Significant genes to transfer",
                       ("Automatic", "Choose K", "Use all significant"), CLIN + "transfer",
                       help=f"Automatic keeps roughly half of the hits. All modes transfer up to {max_genes:,} "
                            "genes in rank order. The full ranking remains available.")
        count = max_genes if mode == "Use all significant" else None
        if mode == "Choose K":
            count = _integer(advanced, "Significant genes (K)", CLIN + "k", 100, 1, min(max_genes, available))
        opts.update(count=count, correction=correction, alpha=alpha, direction=direction, top=top)
        available = top or available
    balancing = _balance(advanced, n, available)
    opts.update(balancing)
    if not rank_test:
        maximum = min(max_genes, available, balancing.get("keep_genes") or max_genes)
        default = 1000 if available >= 2500 else max(5, maximum // 2)
        opts["count"], opts["elbow"] = _gene_number(primary, CLIN, default, maximum)
        advanced.caption("Stratified split · at least 20% held out. Model evaluation requires every group in the holdout.")
        if method in CLASSIFIERS and balancing:
            advanced.caption("Groups are balanced before splitting. Model results describe the balanced subset only.")
    if not rank_test or balancing.get("balance_components"):
        opts["seed"] = _seed(advanced, CLIN)
    return FinderOptions(**opts)
