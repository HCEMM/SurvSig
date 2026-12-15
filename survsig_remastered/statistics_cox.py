"""Applied cluster Cox regression and its exports, isolated to one Streamlit session."""

from dataclasses import dataclass, field

import numpy as np
import pandas as pd
import streamlit as st

from .analysis_ui import summary_metrics
from .cohort import CohortData
from .finder_core import FinderCache
from .numerical_cache import _content_key
from .results_export import CsvResult
from .sample_processing import finder_note, sample_summary
from .ssgsea_cox import _reference_selectors
from .ssgsea_cox_model import AGE_FIELDS
from .ssgsea_plots import panels
from .statistics_cox_model import (
    AGE_SOURCES, cox_samples, fit_cluster_cox, grouping_source, prepare_statistics_cox, selected_cox_frame,
    statistics_cox_sources,
)
from .statistics_cox_plots import render_cox_forest, render_ph_plot
from .statistics_session import EXPLORATORY, _sources, origin

_KEY = "_statistics_cox"


@dataclass
class _CoxSession:
    # One private byte budget for prepared data and fits. FinderCache also
    # enforces ML_CACHE_TTL_SECONDS before any read, including hidden exports.
    cache: FinderCache = field(default_factory=lambda: FinderCache(max_entries=8, max_bytes=16 * 1024**2))
    # Displaying a long series must never evict a fitted model or its export tables.
    curves: FinderCache = field(default_factory=lambda: FinderCache(max_entries=2, max_bytes=8 * 1024**2))
    current: tuple | None = None


def clear_statistics_cox() -> None:
    st.session_state.pop(_KEY, None)


def _identity(data, labels):
    # Hash only the clinical sources the shared Cox engine uses. Include all
    # clustered IDs and labels, even if an endpoint or a covariate is missing.
    mapping = statistics_cox_sources(data)
    sources = set(mapping.values()).difference({"Cluster"}) | {AGE_SOURCES.get(data.cohort)}
    fields = [name for name in data.annotations if name in sources]
    return ("statistics-cox-v3", data.cohort, data.endpoint, data.cache_token, labels.attrs.get("sample_annotation"),
            _content_key(labels.to_frame("Cluster")),
            _content_key(data.survival.reindex(labels.index)),
            _content_key(data.annotations.loc[labels.index, fields]))


def _tables(data, result, samples, minimum, exploratory, annotation=None):
    tables = {}
    for key, frame in (
        ("estimates", result.estimates), ("models", result.models),
        ("global_test", result.global_test), ("samples", samples),
        ("ph_tests", result.diagnostics), ("scaled_schoenfeld", result.residuals),
    ):
        if frame.empty:
            continue
        table = frame.copy(deep=False)
        table["Cohort"] = data.cohort
        table["Endpoint"] = data.endpoint
        if annotation:
            table["Grouping annotation"] = annotation
        if key == "models":
            table["Minimum category size"] = minimum
        if exploratory:
            table["Interpretation"] = EXPLORATORY
        tables[f"statistics_cox_{key}.csv"] = CsvResult(table, index=False)
    return tables


def _display_variables(table, annotation):
    """Keep Cluster as the model's internal key but identify its source on screen."""
    if not annotation:
        return table
    if "Variable" in table:
        return table.replace({"Variable": {"Cluster": annotation}})
    return table.assign(Variables=table.Variables.str.replace("Cluster", annotation, regex=False))


@st.fragment
def _diagnostics(result, annotation=None):
    with st.expander("Model diagnostics", key=f"{_KEY}:diagnostics", on_change="rerun") as panel:
        if not panel.open:
            return
        if result.diagnostic_issue:
            st.info(f"Proportional hazards diagnostics are unavailable. {result.diagnostic_issue}")
            return
        st.markdown("**Proportional hazards by contrast**")
        st.caption(
            "Each PH test uses scaled Schoenfeld residuals and Kaplan–Meier transformed time. "
            "Small uncorrected p-values can signal a time-varying effect. "
            "The plot shows the observed event times in months."
        )
        table, plot = panels(minimum=460)
        diagnostics = _display_variables(result.diagnostics, annotation)
        with table:
            st.dataframe(diagnostics.drop(columns=["Time transform", "Term", "Model"]),
                         hide_index=True, width="stretch",
                         column_config={"PH p": st.column_config.NumberColumn(format="%.4g")})
        with plot:
            render_ph_plot(diagnostics, result.residuals)


def _show_result(result, palette, data, samples, cache, key, exploratory, annotation=None):
    from .statistics_curves import render_survival_curves
    from .statistics_swimmer import render_swimmer

    primary = result.models.iloc[0]
    noun = "group" if annotation else "cluster"
    clinical_only = result.global_test.empty
    if clinical_only:
        st.markdown(f"**Clinical only**  ·  {primary.Samples} samples  ·  {primary.Parameters} model parameters")
        st.caption(f"Sample {noun} is excluded from this model. {noun.capitalize()} contrasts and curves are unavailable.")
    else:
        test = result.global_test.iloc[0]
        st.markdown(
            f'**Global {noun} test**  ·  LR χ²({test.df}) = {test["LR statistic"]:.3g}  ·  '
            f'**p = {test["Global cluster p"]:.4g}**  ·  {primary.Parameters} model parameters'
        )
        st.caption(
            f"{test.Model} vs {test.Baseline.lower()} model on the same {test.Samples} samples. "
            f"This tests the contribution of all {noun} contrasts within this cohort. "
            "It does not establish predictive performance in independent data."
        )
    if primary.Events <= primary.Parameters:
        st.warning("There are no more events than coefficients. Estimates may be unstable. "
                   "Consider fewer covariates.")
    with st.container(width=1300):
        render_cox_forest(result.estimates, palette, annotation=annotation)
    if clinical_only:
        right = st.container()
    else:
        left, right = panels(minimum=510)
        with left:
            render_survival_curves(result, palette, cache, key, data.cohort, data.endpoint, exploratory,
                                   annotation=annotation)
    with right:
        grouping = grouping_source(data, annotation)
        fields = [source for name, source in _sources(data).items() if name != "Age" and source != grouping]
        render_swimmer(samples, data.annotations[fields], palette, annotation=annotation)
    with st.expander("Model and hazard ratios" if clinical_only else "Model comparison and hazard ratios"):
        st.caption("All models use Efron ties. Each Wald p-value tests one contrast against its reference.")
        st.dataframe(_display_variables(result.models, annotation), hide_index=True, width="stretch")
        st.dataframe(_display_variables(result.estimates, annotation), hide_index=True, width="stretch",
                     column_config={"Wald p": st.column_config.NumberColumn(format="%.4g")})
    _diagnostics(result, annotation)


def _field_label(field):
    if field == "Cluster":
        return "Sample cluster"
    if field.startswith("ST_") or origin(field) == "Molecular":
        return f"{field} (molecular)"
    return field


def render_statistics_cox(
    data: CohortData, labels: pd.Series, palette: dict, exports: dict, *,
    active: bool, exploratory: bool = False,
) -> None:
    """Validate existing exports even on hidden reruns, without fitting or plotting."""
    for name in tuple(exports):
        if name.startswith("statistics_cox_"):
            del exports[name]
    session = st.session_state.get(_KEY)
    if not active and (session is None or session.current is None):
        return
    annotation = labels.attrs.get("sample_annotation")
    noun = "group" if annotation else "cluster"
    population = "grouped" if annotation else "clustered"
    if data.survival.empty or labels.empty:
        clear_statistics_cox()
        if active:
            st.info(f"No {data.endpoint} survival data are available for the {population} samples.")
        return
    source = _identity(data, labels)
    if session is None:
        session = st.session_state[_KEY] = _CoxSession()
    previous, session.current = session.current, None
    if not active:
        if previous[:2] == (source, exploratory):
            cached = session.cache.get(previous)
            if cached is not None:
                session.current = previous
                exports.update(cached[1])
        return

    if exploratory:
        st.warning(finder_note(exports, data.cohort, f"{data.endpoint} Status (event)") or EXPLORATORY)
    if data.cohort == "TCGA" and "Cancer Type" in data.annotations:
        if data.annotations.loc[labels.index, "Cancer Type"].nunique() > 1:
            st.info("The pooled cohort includes multiple cancer types. Differences in tumor composition "
                    f"and baseline hazards may affect {noun} comparisons.")
    if not labels.index.isin(data.survival.index).any():
        st.info(f"No {population} samples have a valid {data.endpoint} endpoint.")
        return

    scope = f"{_KEY}:{data.cohort}:{data.endpoint}"
    summary = st.container()
    with st.container(horizontal=True, vertical_alignment="bottom"):
        selection = st.container()
        settings = st.popover("Model settings", icon=":material/tune:", key=f"{_KEY}:settings")
        include_cluster = settings.toggle(
            f"Include sample {noun}", value=True, key=f"{scope}:include_cluster", persist_state="page",
            help=f"Turn off to fit one model with up to five clinical or molecular variables in {population} samples.",
        )
        minimum = settings.number_input("Minimum samples per category", 1, 10, 3,
                                        persist_state="page", key=f"{scope}:minimum")
        inputs = session.cache.get_or_compute(
            ("inputs", source, minimum), lambda: prepare_statistics_cox(data, labels, minimum),
        )
        if inputs.frame.empty:
            selection.info(f"No {population} samples have a valid {data.endpoint} endpoint.")
            return
        if include_cluster and "Cluster" not in inputs.options:
            selection.info(f"Fewer than two sample {noun}s meet the minimum size among valid endpoints. "
                           f"In Model settings, lower the threshold or turn off Include sample {noun}.")
            return
        settings.caption("This minimum applies to each categorical variable, first among valid endpoints "
                         "and again among complete cases. Smaller levels are treated as missing.")
        options = [field for field in inputs.options if field != "Cluster"]
        scope += ":cluster" if include_cluster else ":clinical_only"
        clinical = tuple(selection.multiselect(
            "Covariates", options, default=inputs.defaults, max_selections=4 if include_cluster else 5,
            format_func=_field_label, placeholder=f"{noun.capitalize()} only" if include_cluster else "Choose covariates",
            key=f"{scope}:clinical:{options!r}", persist_state="page",
            help=(f"Sample {noun} is included. Select up to four additional variables." if include_cluster
                  else f"Choose one to five variables. Sample {noun} will be excluded from this model."),
        ))
    if not include_cluster:
        if not clinical:
            st.info("Select one to five covariates for the clinical-only model.")
            return
        st.caption(f"Clinical only · Sample {noun} is excluded from the model.")
    age = bool(set(AGE_FIELDS).intersection(clinical))
    years = settings.selectbox("Age unit", [1, 10], format_func=lambda n: "1 year" if n == 1 else "10 years",
                               key=f"{scope}:years", persist_state="page", disabled=not age)
    if not age:
        years = 1
    fields = ("Cluster", *clinical) if include_cluster else clinical
    frame = session.cache.get_or_compute(
        ("complete", source, minimum, fields), lambda: selected_cox_frame(inputs, fields, minimum),
    )
    complete = frame.dropna()
    categorical = tuple(field for field in fields if field not in AGE_FIELDS)
    if age:
        st.caption("Age is modeled continuously, per year." if years == 1
                   else "Age is modeled continuously, per 10 years.")
    samples = cox_samples(labels, frame, fields)
    cases = len(complete)
    events = int(complete.Status.sum())
    with summary:
        summary_metrics("statistics-summary", {
            f"{population.capitalize()} samples": len(labels), f"Valid {data.endpoint} endpoints": len(frame),
            "Complete cases": cases, "Events": events,
        }, minimum=140)
    if cases < len(labels):
        st.caption(f"{len(labels) - len(frame)} missing or invalid endpoints · "
                   f"{len(frame) - cases} missing or filtered covariate or {noun} values. "
                   "All models use the same complete cases.")
    sample_summary("statistics_cox", {
        "Selected samples": len(data.annotations), f"{population.capitalize()} samples": len(labels),
        f"Valid {data.endpoint} endpoints": len(frame), "Complete Cox cases": cases,
    }, lambda: samples.rename(columns={"Cluster": annotation}) if annotation else samples, hide_index=True,
        caption="The table follows the current covariate selection. A blank Missing or filtered field "
                "means that the sample is eligible for all models.")

    def field_label(field):
        return annotation if annotation and field == "Cluster" else _field_label(field)

    constant = [field for field in fields if complete[field].nunique() < 2]
    if constant and cases:
        st.warning("Fewer than two observed values remain among complete cases for "
                   + ", ".join(map(field_label, constant)) + ". Check covariates and Model settings.")
        return
    references = _reference_selectors(complete, categorical, scope, field_label, complete_cases=True) if cases else {}
    requested = st.button("Fit Cox model", key=f"{scope}:fit", disabled=not events, type="primary")
    if not events:
        st.warning("No events remain among complete cases. Try fewer covariates or another endpoint.")
        return
    key = (source, exploratory, minimum, fields, tuple(references.items()), years)
    if not requested and key != previous:
        return
    cached = session.cache.get(key)
    if cached is None:
        if not requested:
            return
        try:
            with st.spinner("Fitting Cox models…"):
                result = fit_cluster_cox(complete, clinical, references, age_years=years, total=len(labels),
                                         include_cluster=include_cluster)
        except (ValueError, ArithmeticError, np.linalg.LinAlgError) as error:
            st.warning(f"The Cox model could not be fitted. {error}")
            return
        tables = _tables(data, result, samples, minimum, exploratory, annotation)
        if session.cache.store(key, (result, tables)):
            session.current = key
        else:
            st.info("The result exceeds the session cache limit. Download the tables before changing views.")
    else:
        result, tables = cached
        session.current = key
    exports.update(tables)
    _show_result(result, palette, data, samples, session.curves, key, exploratory, annotation)
