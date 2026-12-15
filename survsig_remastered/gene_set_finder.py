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
from .finder_reference import REFERENCE_PENDING, select_reference
from .finder_session import apply_finder, label_key, model_exports, scope_options
from .gene_input import GeneSelection, select_input
from .gene_mapping import _dictionary_source
from .gene_subset import clear_gene_subset
from .large_data import gene_limit
from .lung import LUNG_COHORTS
from .results_export import CsvResult

_SESSION = "_finder_cache"
_CURRENT = "_finder_applied"
_MODEL = "finder-model"
_CANDIDATES = "finder-candidates"


def _candidate_key():
    state = st.session_state
    upload = state.get("gene-import:finder-candidates:source")
    return fingerprint(upload.identity if upload else None, state.get("_choices:finder-candidates"),
                       state.get("finder_pasted", ""), _dictionary_source())


def _source_controls(active, legacy_root, max_genes, filters, reference_filters):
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
             f"The limit of {max_genes:,} genes applies to K and transfer. Candidate lists may be larger.",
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
    source = select_reference(active, legacy_root, basis, filters, reference_filters=reference_filters)
    return source, prefix, candidates == "Custom list", policy == POLICIES[1]


def _restrict(source, paths, exports):
    with st.expander("Candidate genes", expanded=True):
        try:
            candidates = select_input(source, paths, exports, slot=_CANDIDATES, visible=True)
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
    if subset.columns.equals(source.expression.columns):
        return replace(source, expression=subset), report
    samples = subset.columns
    return replace(source, expression=subset, annotations=source.annotations.loc[samples],
                   survival=source.survival.loc[samples[samples.isin(source.survival.index)]]), report


def _compatible_target(run, active, key, filters):
    if run.target_key == key:
        return True
    # Only an independent reference with a known dataset revision can
    # keep its ranking across changes to the target sample columns.
    settings = run.settings.iloc[0]
    return (filters is not None and bool(active.cache_token)
            and settings["Active cohort"] == active.cohort and settings["Active revision"] == active.cache_token)


def _current_hidden(run, active, legacy_root, filters):
    state = st.session_state
    if state.get(f"finder_reference:{active.cohort}", run.basis) != run.basis:
        return False
    if (state.get("gf_mode") == "Clinical groups") != run.options.clinical:
        return False
    # A widget event and a tab switch can arrive together. Check the controls
    # behind scope_options without changing the meaning of draft K, seed, etc.
    if run.options.clinical:
        prefix = CLIN
        fields = ("field", "groups:" + run.options.field, "scope:" + run.options.method, "top",
                  "balance", "balance_top", "pca", "components", "representative", "distance", "reduce", "keep")
    else:
        prefix = EXPR
        fields = ("filter", "variance_source")
    for field in ("method", "policy", *fields):
        key = prefix + field
        if key in run.edits and state.get(key, run.edits[key]) != run.edits[key]:
            return False
    if (state.get("gf_candidates") == "Custom list") != (run.candidate_key is not None):
        return False
    if run.candidate_key is not None and _candidate_key() != run.candidate_key:
        return False
    if run.basis == active.cohort:
        if filters is None:
            return run.labels == label_key(active, run.options.field)
        field = run.options.field
        return not field.endswith(" Status (event)") or field == f"{active.endpoint} Status (event)"
    # No reference load or new statistical work is allowed on a hidden tab.
    return bool(run.revision and cohort_revision(legacy_root, run.basis) == run.revision)


def _fill_suggestion(prefix, count):
    """Update the draft only. Applying it remains an explicit action."""
    st.session_state[prefix + "count"] = count


def _edit(active, legacy_root, paths, exports, key, cache, run, max_genes, filters):
    reference_filters = {}
    reference, prefix, restricted, legacy = _source_controls(
        active, legacy_root, max_genes, filters, reference_filters,
    )
    if reference is None:
        return None, None
    source = reference
    candidates = candidate_key = None
    if not source.expression.shape[1]:
        st.info("Select reference subtypes with at least one sample.")
        return None, None
    if restricted:
        source, candidates = _restrict(reference, paths, exports)
        if source is None:
            return None, None
        candidate_key = _candidate_key()
    else:
        clear_gene_subset(_CANDIDATES)
    source_key = key if source is active else cohort_key(source)
    if prefix == EXPR:
        options = expression_controls(source, cache, source_key, legacy=legacy,
                                      cross_cohort=reference.cohort != active.cohort, max_genes=max_genes)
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
                    candidates=candidates, edits=edits, reference_filters=reference_filters,
                )
            except (ArithmeticError, ValueError) as error:
                st.warning(f"Could not select genes. {error}")
                return None, None
    elif (run is None or run.source_key != source_key or run.labels != labels
          or run.candidate_key != candidate_key or scope_options(options) != scope_options(run.options)):
        if run is not None and run.source_key != source_key and run.candidate_key == candidate_key:
            st.info("The Finder reference changed. Select Apply Finder settings to rank genes in the new selection.")
        elif run is not None:
            st.info("Finder inputs changed. Select Apply Finder settings to update the gene list.")
        else:
            st.info("Apply Finder settings to rank genes and send the new list to Genes Handling and Clustering.")
        return None, None
    if run.options != options:
        if run.options.count and run.options.count > max_genes:
            st.info(f"The previous K of {run.options.count:,} exceeds the current limit of {max_genes:,}. "
                    "The saved ranking is unchanged. Apply the new K to replace it.")
        else:
            buttons.button("Undo edits", on_click=restore_options, args=(prefix, run.edits), key="gf_restore")
            st.info("Unapplied changes · The results, downloads and other tabs still use the last applied settings.")
        with st.expander("Applied settings"):
            st.dataframe(run.settings, hide_index=True, width="stretch")
    elif not options.elbow:
        suggested = run.result.details.get("Elbow K within limit")
        if suggested and suggested <= max_genes and suggested != run.result.details["Applied K"]:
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
    *, visible: bool = True, filters: dict | None = None,
) -> GeneSelection | None:
    state = st.session_state
    # Streamlit may interrupt any UI or session-state call with a new rerun.
    # An ordinary read must never detach the last applied selection.
    current = state.get(_CURRENT)
    if not visible and current is None:
        return None
    # A hot reload can leave a cache instance with the old packed layout.
    if not isinstance(state.get(_SESSION), FinderCache):
        state[_SESSION] = FinderCache()
    cache = state[_SESSION]
    run = cache.get(APPLIED_REPORT, defer_ranking=not visible) if current else None
    if current and run is None:
        st.sidebar.info("The Finder result expired or was evicted. Open Gene Set Finder and apply the settings again.")
    max_genes = gene_limit(active.expression.shape[1])
    target_key = cohort_key(active)
    if run and (run.identity != current or not _compatible_target(run, active, target_key, filters)):
        run = None
    source = None
    try:
        if visible:
            run, source = _edit(active, legacy_root, paths, exports, target_key, cache, run, max_genes, filters)
        elif run and not _current_hidden(run, active, legacy_root, filters):
            run = None
        elif run and state.get(REFERENCE_PENDING):
            st.sidebar.info("Open Gene Set Finder to check the changed reference filters before using the list.")
            return None
        if run is None:
            if current and state.get(_CURRENT) == current:
                state.pop(_CURRENT, None)
            return None
        if len(run.result.genes) > max_genes:
            st.sidebar.warning(f"The applied list exceeds the current limit of {max_genes:,} genes. "
                               "Narrow the active cohort or apply a smaller selection in Gene Set Finder.")
            return None
        selection = run.handoff(active, paths)
        exports.update(run.exports(active, selection))
    except Exception:
        # A failed computation is different from Streamlit's rerun control flow.
        if current and state.get(_CURRENT) == current:
            state.pop(_CURRENT, None)
        raise
    if run.identity != current:
        cache.discard(_MODEL)
        complete = cache.store(APPLIED_REPORT, run)
        if complete or cache.store(APPLIED_REPORT, run.handoff_only()):
            state[_CURRENT] = run.identity
            if not complete:
                st.warning("Only the gene list and settings fit in the session cache. Download the full report now.")
        else:
            state.pop(_CURRENT, None)
            st.warning("The selection exceeds the session cache limit. Download it before changing views.")
    if visible and state.get(REFERENCE_PENDING):
        state.pop(REFERENCE_PENDING, None)
    if run.target_key != target_key:
        sent = 0 if selection is None else len(selection.selected)
        if sent != len(run.result.genes):
            st.sidebar.warning(f"{sent:,} of {len(run.result.genes):,} applied genes are measured in the active samples.")
        if visible:
            st.caption(f"The ranking and report reflect the last Apply. Currently transferring {sent:,} genes "
                       f"to {active.expression.shape[1]:,} active samples.")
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
