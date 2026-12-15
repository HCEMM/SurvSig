"""Statistics views for the applied sample clusters."""

from __future__ import annotations

from functools import partial

import pandas as pd
import streamlit as st

from .analysis_ui import analysis_heading, download_tables
from .cluster_colors import cluster_palette
from .finder_core import fingerprint
from .sample_processing import finder_note
from .statistics_session import (
    AssociationSession, Options, _sources, export_associations, finder_outcome, origin,
    sample_labels, standalone_annotations,
)

_SESSION = "_statistics_session"
_CLINICAL = "Clinical associations"
_COX = "Cox regression"
_DOWNLOADS = {
    "overview": "Clinical overview",
    "table1": "Clinical summary · Table 1",
    "associations": "Test settings",
    "pairwise": "Pairwise comparisons",
    "pairwise_p": "Pairwise p-values",
    "pairwise_bh": "BH-adjusted pairwise p-values",
    "counts": "Observed counts",
    "expected": "Expected counts",
    "residuals": "Standardized residuals",
    "cox_estimates": "Hazard ratios",
    "cox_models": "Model summaries",
    "cox_global_test": "Joint cluster test",
    "cox_samples": "Samples and exclusions",
    "cox_ph_tests": "Proportional hazards tests",
    "cox_scaled_schoenfeld": "Scaled Schoenfeld residuals",
}
_NUMBERS = {
    name: st.column_config.NumberColumn(format="%.4g")
    for name in ("p", "BH p", "Statistic", "Effect size", "Lower 95% CI", "Upper 95% CI")
}


def _settings(panel, features, scope):
    with panel.expander("Association settings"):
        fields = st.multiselect("Variables for global tests", list(features), default=list(features),
                                persist_state="page", key="statistics_fields_" + scope)
        st.caption("BH correction uses all testable variables selected here. Sorting and searching keep this set.")
        yates = st.toggle("Yates correction for asymptotic 2 × 2 tests", value=True,
                          key="statistics_yates", persist_state="page")
        st.caption("If any expected count is below five, use two-sided Fisher for 2 × 2 tables "
                   "or Monte Carlo Pearson χ² with fixed margins for larger tables.")
        controls = st.grid(2, min_column_width=160)
        samples = controls.cell().selectbox("Monte Carlo resamples", [999, 9999, 49999], index=1,
                                           key="statistics_mc", persist_state="page")
        seed = controls.cell().number_input("Random seed", 0, 2147483647, 42,
                                             key="statistics_seed", persist_state="page")
    return fields, Options(yates, samples, seed)


def _samples(panel, data, labels, values, excluded):
    with panel.expander("Samples and exclusions", key="statistics_samples", on_change="rerun") as box:
        if not box.open:
            return
        status = "grouped" if labels.attrs.get("sample_annotation") else "clustered"
        st.write(f"{len(data.annotations):,} selected · {len(labels):,} {status} · "
                 f"{values.count():,} with {values.name}")
        st.caption("Missing values are excluded separately for each variable. Survival data are optional here. "
                   "Check whether repeated samples belong to the same patient before interpreting tests.")
        totals = values.groupby(labels, sort=False).agg(["size", "count"])
        if annotation := labels.attrs.get("sample_annotation"):
            totals.index.name = annotation
        totals["Missing"] = totals["size"] - totals["count"]
        st.dataframe(totals.rename(columns={"size": status.capitalize(), "count": "Observed"}), width="stretch")
        for reason in dict.fromkeys(excluded.values()):
            st.caption(reason + " · " + ", ".join(k for k, v in excluded.items() if v == reason))


def _choose_row(table_key, fields, field_key):
    rows = st.session_state[table_key]["selection"]["rows"]
    if rows and rows[0] < len(fields):
        st.session_state[field_key] = fields[rows[0]]


def _choose_variable(table_key, fields, field_key):
    position = fields.index(st.session_state[field_key])
    st.session_state[table_key] = {"selection": {"rows": [position]}}


def _overview(overview, scope, *, noun="cluster"):
    fields = overview.Variable.to_list()
    field_key = "statistics_variable_" + scope
    table_key = "statistics_rows_" + scope
    st.subheader("Clinical overview", anchor=False)
    st.caption(f"Select a row to compare {noun}s below. Global BH correction · "
               f"{overview.p.notna().sum()} tests across {len(fields)} variables.")
    frame = overview.copy()
    frame["Source"] = frame.Variable.map(origin)
    st.dataframe(
        frame, hide_index=True, width="stretch", height=min(350, len(frame) * 35 + 38),
        column_order=["Variable", "N", "Missing", "Test", "Effect", "Effect size", "p", "BH p",
                      "Type", "Source", "Statistic", "Resamples", "Seed", "Note"],
        column_config={**_NUMBERS, "Variable": st.column_config.TextColumn(width=154, pinned=True)},
        on_select=partial(_choose_row, table_key, fields, field_key),
        selection_mode="single-row", key=table_key,
    )
    return st.selectbox(f"Compare {noun}s by", fields, key=field_key, persist_state="page",
                        on_change=_choose_variable, args=(table_key, fields, field_key))


@st.fragment
def _extra_tables(table, detail, *, noun="cluster"):
    if detail is not None:
        count = detail.pairwise.p.notna().sum()
        with st.expander(f"Pairwise comparisons · {count} tests", on_change="rerun", key="statistics_pairs") as box:
            if box.open:
                st.caption(f"Exploratory · BH correction across testable {noun} pairs for this variable only.")
                st.dataframe(detail.pairwise, width="stretch", hide_index=True, column_config=_NUMBERS)
                metric = st.segmented_control("Pairwise matrix", ["p", "BH p"], default="BH p",
                                              required=True, key="statistics_matrix")
                matrix = detail.matrices[metric]
                st.dataframe(matrix.map(lambda x: x if x in ("", "NA") else f"{float(x):.4g}"),
                             width="stretch")
                st.caption("A is the column, B is the row. NA marks an unavailable test.")
        if not detail.counts.empty:
            with st.expander("Observed counts, expected counts and standardized residuals",
                             key="statistics_counts", on_change="rerun") as box:
                if box.open:
                    for label, frame in (("Observed", detail.counts), ("Expected", detail.expected),
                                         ("Standardized residuals", detail.residuals)):
                        st.write(label)
                        st.dataframe(frame, width="stretch")
    with st.expander("Clinical summary · Table 1", key="statistics_table1", on_change="rerun") as box:
        if box.open:
            st.caption("Categorical · n/N (%) among observed samples. Continuous · median [Q1, Q3]. "
                       "Missing · n/N (%) among all samples. Use Download tables for the CSV.")
            st.dataframe(table, hide_index=True, column_config=_NUMBERS, width="stretch")


def _annotation_order(labels):
    _, style = st.session_state.get("_clustering_heatmap_render", (None, None))
    if hasattr(style, "order"):
        order = style.order.columns.order
        if labels.attrs.get("sample_annotation"):
            # Missing groups remain on the heatmap but not in clinical tests.
            order = order[order.isin(labels.index)]
        if len(order) == len(labels) and order.is_unique and order.isin(labels.index).all():
            return labels.reindex(order)
    return labels.iloc[labels.factorize(sort=False)[0].argsort(kind="stable")]


def _associations(data, labels, palette, exports, *, active, finder):
    session = st.session_state.get(_SESSION)
    if session is None:
        if not active:
            return
        session = st.session_state[_SESSION] = AssociationSession()
    if not active and session.current is None:
        return
    base, source, raw = session.inputs(data, labels)
    annotation = labels.attrs.get("sample_annotation")
    noun = "group" if annotation else "cluster"
    if not active:
        restored = session.restore(source)
        if restored is not None:
            export_associations(exports, *restored, cohort=data.cohort, finder=finder, annotation=annotation)
        return
    session.current = None
    features, excluded = session.features(source, raw)
    if features.empty:
        st.info("No clinical or molecular variable has two observed values in this selection. "
                "Broaden the subtype filter or choose another dataset.")
        return
    panels = st.grid(2, min_column_width=265)
    scope = fingerprint(data.cohort, tuple(features)).hex()[:16]
    fields, options = _settings(panels.cell(), features, scope)
    sample_panel = panels.cell()
    if not fields:
        st.info("Select at least one variable in Association settings.")
        return
    if finder in fields:
        st.warning(f"{finder} · {finder_note(exports, data.cohort, finder)}")
    key, (overview, table) = session.overview(base, features[fields], labels, options)
    name = _overview(overview, fingerprint(scope, tuple(fields)).hex()[:16], noun=noun)
    values = features[name]
    _samples(sample_panel, data, labels, values, excluded)
    row = overview.loc[overview.Variable == name].iloc[0]
    note = row["Note"] if pd.notna(row["Note"]) else ""
    st.caption(f"{origin(name)} · {row.N:,}/{len(labels):,} observed · {row.Missing:,} missing · "
               f"{row.Test}" + (f" · {note}" if note else ""))
    detail_key = detail = None
    categorical = features.select_dtypes(exclude="number")
    large = len(palette) > 20 or (name in categorical and values.nunique() > 40)
    if not large or st.toggle(
        f"Calculate all {len(palette) * (len(palette) - 1) // 2:,} pairs for {name}",
        key=f"statistics_large:{len(palette)}:{scope}:{name}",
        help="Large comparisons can take longer. Global results and Table 1 are already available.",
    ):
        detail_key, detail = session.detail(base, values, labels, options)
    session.current = source, key, detail_key, name
    export_associations(exports, overview, table, name, detail, options, cohort=data.cohort, finder=finder,
                        annotation=annotation)
    from .statistics_clinical_extra import render_clinical_extra
    from .statistics_plots import render_annotation_overview, render_association_plots

    if detail is not None and large:
        st.caption("Large comparison · see Pairwise comparisons below and use Download tables for the full results.")
    elif detail is not None:
        render_association_plots(labels, values, detail, palette)
        st.caption(f"Pairwise BH correction · {detail.pairwise.p.notna().sum()} tests for {name}." +
                   (" Positive rank-biserial values favor higher observations in A." if name == "Age" else ""))
    render_clinical_extra(overview, labels, categorical, palette, name, detail)
    _extra_tables(table, detail, noun=noun)
    if not categorical.empty:
        ordered = _annotation_order(labels)
        render_annotation_overview(ordered, categorical, palette)


def render_statistics(data, results, exports, *, active):
    from .analysis_tabs import _analysis_errors

    labels = sample_labels(results.samples, data)
    annotation = labels.attrs.get("sample_annotation")
    if labels.nunique() < 2:
        st.session_state.pop(_SESSION, None)
        if "_statistics_cox" in st.session_state:
            from .statistics_cox import clear_statistics_cox
            clear_statistics_cox()
        if active:
            from .statistics_plots import render_annotation_overview

            analysis_heading("Statistics", f"**{data.cohort}** · {len(data.annotations):,} selected samples in sidebar order")
            if annotation:
                st.info(f"Comparisons and Cox regression require two observed groups in {annotation}. "
                        "Choose a different annotation or broaden the subtype filter.")
            else:
                st.info("Cluster comparisons and Cox regression need at least two sample clusters. "
                        "You can explore the selected samples in Annotation overview now.")
            render_annotation_overview(None, partial(standalone_annotations, data.annotations, _sources(data)), {})
        return
    view = None
    palette = cluster_palette(labels, axis="sample") if active else {}
    if active:
        summary = (f"{len(labels):,} samples · {len(palette)} groups by {annotation}" if annotation else
                   f"{len(labels):,} clustered samples · {len(palette)} sample clusters")
        tools = analysis_heading("Statistics", f"**{data.cohort}** · {summary}", actions=True)
        if annotation:
            missing = len(results.samples) - len(labels)
            st.caption(f"{annotation} defines the groups and is excluded from the other variables." +
                       (f" {missing:,} samples without this annotation are excluded." if missing else ""))
        with st.container(key="statistics-result-switch"):
            view = st.segmented_control("Statistics view", [_CLINICAL, _COX], default=_CLINICAL, required=True,
                                        width="stretch", label_visibility="collapsed",
                                        key="statistics_view", persist_state="page")
    finder = finder_outcome(exports, data)
    with _analysis_errors(_CLINICAL):
        _associations(data, labels, palette, exports, active=view == _CLINICAL, finder=finder)
    if view == _COX or "_statistics_cox" in st.session_state:
        from .statistics_cox import render_statistics_cox
        with _analysis_errors(_COX):
            render_statistics_cox(data, labels, palette, exports, active=view == _COX,
                                  exploratory=finder == f"{data.endpoint} Status (event)")
    if active:
        rows = [("Joint group test" if annotation and key == "cox_global_test" else label, name, exports[name])
                for key, label in _DOWNLOADS.items()
                if key.startswith("cox_") == (view == _COX) and (name := f"statistics_{key}.csv") in exports]
        if rows:
            with tools:
                download_tables("statistics", rows)
