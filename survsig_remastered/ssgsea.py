"""One automatic ssGSEA run for two independently selectable result views."""

from functools import partial

import streamlit as st

from .analysis_clustering import ClusterResults
from .analysis_tabs import LegacyViews, _analysis_errors
from .analysis_ui import analysis_heading
from .cohort import CohortData
from .numerical_cache import _content_key
from .results_export import CsvResult
from .ssgsea_plots import render_distribution
from .ssgsea_scoring import cached_scores, gene_sets, score_key, score_sets
from .ssgsea_survival import clear_survival, render_survival

_ACTIVE = "_ssgsea_active_run"


def long_score_csv(scores) -> bytes:
    """Build the original per-sample NES layout only on explicit download."""
    table = scores.rename_axis("Sample ID").melt(
        ignore_index=False, var_name="Cluster", value_name="ssGSEA",
    ).sort_values("ssGSEA", kind="stable")
    return table.to_csv().encode("utf-8")


def _clear_run():
    st.session_state.pop(_ACTIVE, None)
    if "_ssgsea_surv_grouping" in st.session_state:
        clear_survival()
    st.session_state.pop("_ssgsea_compare_selection", None)
    st.session_state.pop("_ssgsea_compare_active_scan", None)


def _scoring_controls(sets):
    row = st.container(horizontal=True, vertical_alignment="bottom")
    options = [name for name in sets if name != "All Genes"]
    previous = st.session_state.get("_ssgsea_surv_options", [])
    if previous != options:
        # Keep a deliberate subset (including All Genes alone) if only
        # unselected names changed. An all-cluster selection follows new names.
        chosen = st.session_state.get("ssgsea_surv_sets", previous)
        if set(chosen) == set(previous) or not set(chosen).issubset(options):
            st.session_state.pop("ssgsea_surv_sets", None)
        st.session_state["_ssgsea_surv_options"] = options
    if options:
        chosen = row.multiselect(
            "Gene sets to score", options, default=options, persist_state="page", key="ssgsea_surv_sets",
            format_func=lambda name: f"{name} ({len(sets[name])})",
            help="All Genes is always included. Clear this selection to score it alone.",
        )
    else:
        chosen = []
        row.write(f"**All Genes** · {len(sets['All Genes']):,} genes from Clustering")
    with row.popover("Scoring settings", icon=":material/tune:"):
        sample = st.selectbox("Sample normalization", ["None", "rank", "log", "log_rank"],
                              persist_state="page", key="ssgsea_surv_sample_norm")
        correlation = st.selectbox("Correlation normalization", ["None", "rank", "symrank", "zscore"],
                                   persist_state="page", key="ssgsea_surv_correl_norm")
        weight = st.slider("Weight", 0.0, 1.0, 0.25, 0.01, persist_state="page", key="ssgsea_surv_weight")
    selected = tuple(name for name in sets if name in chosen or name == "All Genes")
    return selected, sample, correlation, weight


def _scores(data, samples, sets, seed, active):
    previous = st.session_state.get(_ACTIVE)
    if active:
        params = _scoring_controls(sets)
    elif previous is not None and data.cache_token:
        params = previous[1]
    else:
        return None

    names, sample, correlation, weight = params
    if not set(names).issubset(sets):
        _clear_run()
        return None
    selected = {name: sets[name] for name in names}
    args = data, samples, selected, seed, sample, correlation, weight
    revision = score_key(*args)
    if not active:
        # Never fit while the user is working on a different main tab.
        if revision != previous[0] or (names == previous[2] and set(sets) != set(names)):
            _clear_run()
            return None
        scores = cached_scores(revision, names)
        if scores is None:
            _clear_run()
            return None
        return scores, revision

    scores = score_sets(*args)
    if revision is None:
        # Unversioned inputs bypass expression caching. Bind the current
        # survival controls to the exact scores and their sample IDs.
        revision = (data.cohort, params, seed, _content_key(scores))
    if previous is None or revision != previous[0]:
        _clear_run()
    if st.session_state.get("_ssgsea_display_names") != names:
        st.session_state.pop("ssgsea_surv_shown", None)
        st.session_state.pop("ssgsea_surv_custom_order", None)
        st.session_state["_ssgsea_display_names"] = names
    st.session_state[_ACTIVE] = revision, params, tuple(sets)
    details = [f"All Genes ({len(sets['All Genes']):,}) included",
               f"{len(names)} gene set{'s' if len(names) != 1 else ''} scored"]
    if sample != "None":
        details.append(f"Sample normalization {sample}")
    if correlation != "None":
        details.append(f"Correlation normalization {correlation}")
    st.caption(" · ".join([*details, f"Weight {weight:g}", f"Seed {seed}"]))
    if scores.isna().any().any():
        st.warning("Some NES values are unavailable. Each analysis uses only finite scores.")
    return scores, revision


@st.fragment
def _distribution(scores, samples, annotations):
    with st.expander("NES distributions", expanded=True, key="ssgsea_distributions",
                     on_change="rerun") as panel:
        if panel.open:
            st.caption(f"{len(scores):,} samples · Normalized enrichment scores (NES). "
                       "Hiding sets only changes this plot.")
            render_distribution(scores, samples, annotations)


@st.fragment
def _score_table(scores):
    with st.expander("Score table", key="ssgsea_score_table", on_change="rerun") as panel:
        if not panel.open:
            return
        st.caption(" · ".join(f"{name} ({size:,} matched genes)"
                              for name, size in scores.attrs["matched_genes"].items()))
        st.dataframe(scores, width="stretch", lazy=True)
        st.download_button("Download long NES table", data=partial(long_score_csv, scores),
                           file_name="ssgsea_scores_long.csv", mime="text/csv", on_click="ignore")


def render_ssgsea(
    data: CohortData, results: ClusterResults, views: LegacyViews, exports: dict[str, CsvResult],
    *, active: bool,
) -> None:
    if not active and _ACTIVE not in st.session_state:
        return
    if results.processed is None or results.processed.empty or results.genes is None or results.genes.empty:
        _clear_run()
        if active:
            analysis_heading("ssGSEA", f"**{data.cohort}** · {data.expression.shape[1]:,} selected samples")
            st.info("Choose genes in Genes Handling or select Demo under Gene source. "
                    "Clustering supplies the samples and gene sets.")
        return
    samples = results.processed.index
    if active:
        analysis_heading("ssGSEA", f"**{data.cohort}** · {len(samples):,} samples from Clustering · "
                         f"{len(results.genes):,} selected genes")
        # Score with the current controls before filling the shared plot above them.
        distribution_slot = st.container()
    try:
        sets = gene_sets(results)
        run = _scores(data, samples, sets, results.seed, active)
    except ValueError as error:
        _clear_run()
        if active:
            st.warning(str(error))
        return
    if run is None:
        return
    scores, revision = run
    exports["ssgsea_scores.csv"] = CsvResult(scores)
    view = controls = None
    if active:
        with distribution_slot, _analysis_errors("NES distributions"):
            _distribution(scores, results.samples, views.heatmap_annotations)
        _score_table(scores)
        default = "Survival" if scores.index.isin(data.survival.index).sum() >= 2 else "Compare"
        with st.container(key="ssgsea-result-switch"):
            view = st.segmented_control("Result view", ["Survival", "Compare"], required=True, default=default,
                                        key="ssgsea_view", persist_state="page", width="stretch",
                                        label_visibility="collapsed")
        controls = st.container()
    with _analysis_errors("ssGSEA Survival"):
        render_survival(data, views, sets, scores, revision, exports, active=view == "Survival", controls=controls)
    if view == "Compare" or "_ssgsea_compare_selection" in st.session_state:
        from .ssgsea_compare import render_compare

        with _analysis_errors("ssGSEA Compare"):
            render_compare(data, views, results.samples, sets, scores, revision, exports, active=view == "Compare",
                           controls=controls)
