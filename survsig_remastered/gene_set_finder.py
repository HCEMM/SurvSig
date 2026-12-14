"""Visible Finder editor and read-only handoff to the rest of the application."""

from dataclasses import replace
from functools import partial
from pathlib import Path

import streamlit as st

from .analysis_tabs import _analysis_errors
from .analysis_ui import analysis_heading
from .cohort import CohortData
from .cohort_cache import cohort_revision
from .cohort_references import cohort_help
from .finder_controls import (
    CLIN,
    EXPR,
    POLICIES,
    clinical_controls,
    expression_controls,
    reset_options,
    restore_options,
)
from .finder_core import APPLIED_REPORT, FinderCache, cohort_key, fingerprint
from .finder_session import apply_finder, label_key, model_exports, scope_options
from .gene_input import GeneSelection, select_input
from .gene_mapping import _dictionary_source
from .gene_subset import clear_gene_subset
from .large_data import gene_limit
from .lung import LUNG_COHORTS
from .results_export import CsvResult
from .selection import cached_cohort, render_subtype_filter

_SESSION = "_finder_cache"
_CURRENT = "_finder_applied"
_MODEL = "finder-model"
_CANDIDATES = "finder-candidates"


def _candidate_key(max_genes):
    state = st.session_state
    return fingerprint(max_genes, state.get("_choices:finder-candidates"),
                       state.get("finder_pasted", ""), _dictionary_source())


def _source_controls(active, legacy_root, max_genes):
    analysis_heading("Gene Set Finder", f"**{active.cohort}** · {active.expression.shape[1]:,} active samples · "
                     f"{active.expression.shape[0]:,} measured genes · Transfer up to {max_genes:,} genes")
    with st.container(key="finder-result-switch"):
        mode = st.segmented_control(
            "Search by", ("Expression", "Clinical groups"), required=True, default="Expression",
            key="gf_mode", persist_state="page", width="stretch", label_visibility="collapsed",
        )
    controls = st.grid(3, min_column_width=190)
    cohorts = (*LUNG_COHORTS, "TCGA") if active.cohort == "TCGA" else LUNG_COHORTS
    reference_key = f"finder_reference:{active.cohort}"
    basis = controls.cell().selectbox(
        "Reference cohort", cohorts, index=cohorts.index(active.cohort),
        key=reference_key, persist_state="page",
        help="Rank genes in this reference, then transfer exact matches to the active cohort.\n\n"
             + cohort_help(st.session_state.get(reference_key, active.cohort)),
    )
    candidates = controls.cell().selectbox(
        "Candidate genes", ("All measured", "Custom list"), key="gf_candidates", persist_state="page",
        help="Search all measured genes or supply a custom list. "
             f"The active sample count limits both custom lists and transfers to {max_genes:,} genes, "
             "even when you rank genes in a different reference cohort.",
    )
    prefix = EXPR if mode == "Expression" else CLIN
    if st.session_state.get("_gf_basis:" + prefix) != basis:
        reset_options(prefix)
        st.session_state["_gf_basis:" + prefix] = basis
    policy = controls.cell().selectbox(
        "Missing expression", POLICIES, key=prefix + "policy", persist_state="page",
        help="Preserve samples uses measurements per gene where possible, and complete genes for components. "
             "Legacy mode drops samples with incomplete profiles as in the previous Finder.",
    )
    source = active
    if basis != active.cohort:
        source = cached_cohort(legacy_root, basis, "OS", False, ())
        with st.expander("Reference filters") as panel:
            st.caption("Separate reference · OS · no additional cohort exclusions")
            source = render_subtype_filter(source, ("finder_reference", basis), panel)
        if source is None:
            return None, prefix, False, False
    if source is not active:
        st.caption(f"Reference · {source.cohort} · {source.expression.shape[1]:,} samples  /  "
                   f"Active · {active.cohort} · {active.expression.shape[1]:,} samples")
    return source, prefix, candidates == "Custom list", policy == POLICIES[1]


def _restrict(source, paths, exports, max_genes):
    with st.expander("Candidate genes", expanded=True):
        try:
            candidates = select_input(source, paths, exports, slot=_CANDIDATES, visible=True, max_genes=max_genes)
        except ValueError as error:
            st.error(str(error))
            return None, None
    if candidates is None:
        return None, None
    report = candidates.measured_report()
    if not report.empty:
        exports["finder_candidates_mapping.csv"] = CsvResult(report, index=False)
        with st.expander("Candidate mapping"):
            st.dataframe(report, hide_index=True, width="stretch")
    subset = candidates.selected
    if subset is None:
        return None, report
    samples = subset.columns
    return replace(source, expression=subset, annotations=source.annotations.loc[samples],
                   survival=source.survival.loc[samples[samples.isin(source.survival.index)]]), report


def _current_hidden(run, active, key, legacy_root):
    if run is None or run.target_key != key:
        return False
    if run.candidate_key is not None and _candidate_key(gene_limit(active.expression.shape[1])) != run.candidate_key:
        return False
    if run.basis == active.cohort:
        return run.labels == label_key(active, run.options.field)
    # No reference load or new statistical work is allowed on a hidden tab.
    return bool(run.revision and cohort_revision(legacy_root, run.basis) == run.revision)


def _fill_suggestion(prefix, count):
    """Update the draft only. Applying it remains an explicit action."""
    st.session_state[prefix + "count"] = count


def _edit(active, legacy_root, paths, exports, key, cache, run, max_genes):
    reference, prefix, restricted, legacy = _source_controls(active, legacy_root, max_genes)
    if reference is None:
        return None, None
    source = reference
    candidates = candidate_key = None
    if not source.expression.shape[1]:
        st.info("Select reference subtypes with at least one sample.")
        return None, None
    if restricted:
        source, candidates = _restrict(reference, paths, exports, max_genes)
        if source is None:
            return None, None
        candidate_key = _candidate_key(max_genes)
    else:
        clear_gene_subset(_CANDIDATES)
    source_key = key if source is active else cohort_key(source)
    if prefix == EXPR:
        options = expression_controls(source, cache, source_key, legacy=legacy,
                                      cross_cohort=reference is not active, max_genes=max_genes)
    else:
        options = clinical_controls(source, legacy=legacy, max_genes=max_genes)
    buttons = st.container(horizontal=True)
    requested = buttons.button("Apply Finder settings", key="gf_apply", disabled=options is None, type="primary")
    buttons.button("Reset settings", on_click=reset_options, args=(prefix,), key="gf_reset")
    if options is None:
        return None, None
    labels = label_key(reference, options.field)
    if requested:
        edits = {k: v for k, v in st.session_state.items() if k.startswith(prefix)}
        progress = (f"Ranking genes and fitting {options.classifier} in the reference cohort…"
                    if options.classifier else "Ranking genes and checking expression in the active cohort…")
        with st.spinner(progress):
            try:
                run = apply_finder(
                    source, active, options, cache, source_key, key, labels=labels, candidate_key=candidate_key,
                    candidates=candidates, edits=edits,
                )
            except (ArithmeticError, ValueError) as error:
                st.warning(f"Could not select genes. {error}")
                return None, None
        cache.discard(_MODEL)
        if not cache.store(APPLIED_REPORT, run):
            if cache.store(APPLIED_REPORT, run.handoff_only()):
                st.warning("Only the gene list and settings fit in the session cache. Download the full report now.")
            else:
                st.warning("The selection exceeds the session cache limit. Download it before changing views.")
    elif (run is None or key != run.target_key or run.source_key != source_key or run.labels != labels
          or run.candidate_key != candidate_key or scope_options(options) != scope_options(run.options)):
        st.info("Apply Finder settings to rank genes and send the new list to Genes Handling and Clustering.")
        return None, None
    if run.options != options:
        buttons.button("Undo edits", on_click=restore_options, args=(prefix, run.edits), key="gf_restore")
        st.info("Unapplied changes · The results, downloads and other tabs still use the last applied settings.")
        with st.expander("Applied settings"):
            st.dataframe(run.settings, hide_index=True, width="stretch")
    elif not options.elbow:
        suggested = run.result.details.get("Elbow K within limit")
        if suggested and suggested != run.result.details["Applied K"]:
            buttons.button("Use suggested K", key="gf_suggest", on_click=_fill_suggestion, args=(prefix, suggested),
                           help=f"Set Top genes (K) to {suggested:,} within the active limit. "
                                "Select Apply Finder settings to update the results.")
    return run, source


def _models(run, source, cache, exports, visible):
    opts = run.options
    if not opts.f_ranking or (run.packed_ranking is None and run.result.table.empty):
        return
    if opts.classifier:
        if visible and run.model_result is not None:
            panel = st.expander(f"Model results · {opts.classifier}")
            panel.caption("One exploratory split within the reference cohort, using the top K genes before transfer. "
                          "Predictions do not change the gene list.")
            if opts.balance:
                panel.caption("Balancing used the reference samples before splitting. Interpret these results "
                              "as a description of the balanced subset only.")
            _model_tables(panel, opts.classifier, exports)
        return
    record = cache.get(_MODEL)
    if record is not None and record[0] != run.identity:
        record = None
    panel = None
    if visible:
        panel = st.expander("Model evaluation · optional")
        if opts.legacy or opts.balance:
            panel.info("Use Preserve samples and disable balancing to evaluate a model on a separate holdout.")
            return
        panel.caption("Exploratory evaluation on one reference split. Training uses reference genes before transfer. "
                      "This step cannot change the active list.")
        model = panel.selectbox("Classifier", opts.available_models, key="gf_classifier:" + opts.method,
                                persist_state="page")
        if record and record[1] != model:
            cache.discard(_MODEL)
            record = None
        if panel.button("Evaluate model", key="gf_evaluate"):
            from .finder_stats import evaluate_model
            cache.discard(_MODEL)
            try:
                with st.spinner("Evaluating the reference holdout…"):
                    # The automatic recommendation may have been capped by a different active cohort.
                    fit_options = replace(opts, elbow=False, count=run.result.details["Applied K"]) if opts.elbow else opts
                    metrics, matrix = evaluate_model(source, fit_options, cache, run.source_key, model)
            except (ArithmeticError, ValueError) as error:
                panel.warning(str(error))
                return
            record = run.identity, model, metrics, matrix
            cache.store(_MODEL, record)
    if record is not None:
        _, model, metrics, matrix = record
        exports.update(model_exports(metrics, matrix))
        if panel is not None:
            _model_tables(panel, model, exports)


def _model_tables(panel, model, exports):
    for label, name in (("Model metrics", "finder_model_metrics.csv"),
                        ("Confusion matrix", "finder_confusion_matrix.csv")):
        csv = exports[name]
        table = csv.table
        if name == "finder_model_metrics.csv":
            score = table["Balanced accuracy"].iloc[0]
            panel.write(f"**{model} · Balanced accuracy {score:.1%}** · {table['Usable test'].sum():,} test samples")
            table = table[["Group", "Training", "Held out", "Usable test"]]
        else:
            panel.write(f"**{label}** · {model}")
        panel.dataframe(table, hide_index=not csv.index, width="stretch")
        panel.download_button(label + " CSV", data=partial(csv.table.to_csv, index=csv.index), file_name=name,
                              mime="text/csv", key="gf_export_" + name, on_click="ignore")


def render_gene_set_finder(
    active: CohortData, legacy_root: Path, paths: dict[str, str], exports: dict[str, CsvResult],
    *, visible: bool = True,
) -> GeneSelection | None:
    state = st.session_state
    # Invalidate first. An exception, failed apply, empty input or expired report
    # must not bring a stale list back on the next tab switch.
    current = state.pop(_CURRENT, None)
    if not visible and current is None:
        return None
    # A hot reload can leave a cache instance with the old packed layout.
    if not isinstance(state.get(_SESSION), FinderCache):
        state[_SESSION] = FinderCache()
    cache = state[_SESSION]
    run = cache.get(APPLIED_REPORT, defer_ranking=not visible) if current else None
    max_genes = gene_limit(active.expression.shape[1])
    if run and max(len(run.result.genes), run.options.count or 0) > max_genes:
        st.sidebar.warning(f"The previous Finder result exceeds the current limit of {max_genes:,} genes. "
                           "Open Gene Set Finder and apply the settings again.")
        run = None
    if run and run.identity != current:
        run = None
    target_key = cohort_key(active)
    source = None
    if visible:
        run, source = _edit(active, legacy_root, paths, exports, target_key, cache, run, max_genes)
    elif not _current_hidden(run, active, target_key, legacy_root):
        return None
    if run is None:
        return None
    selection = run.handoff(active, paths)
    exports.update(run.exports())
    state[_CURRENT] = run.identity
    if run.compact:
        if visible:
            st.warning("Only the last applied gene list and settings are cached. Apply again for the full report.")
            from .finder_view import render_downloads
            render_downloads(exports)
        return selection
    with _analysis_errors("Model evaluation"):
        _models(run, source, cache, exports, visible)
    if visible:
        with _analysis_errors("Finder results"):
            from .finder_view import render_results
            render_results(source, run.options, run.result, exports)
    return selection
