"""ssGSEA Survival consumes one published Clustering result and its active endpoint."""

from __future__ import annotations

from hashlib import sha256
from time import monotonic

import numpy as np
import streamlit as st

from .analysis_data_cache import cache_analysis_data
from .cache_policy import ML_CACHE_TTL_SECONDS
from .elbow import BOTH, ELBOW
from .numerical_cache import _content_key
from .results_export import CsvResult
from .sample_processing import add_cox_membership, finder_note, restore_survival_tables, sample_summary
from .ssgsea_groups import (
    ELBOW_LABELS,
    default_scan_step,
    elbow_partition,
    group_scores,
    matched_scores,
    valid_endpoint,
)
from .ssgsea_plots import (
    export_profile,
    group_color_settings,
    jitter_plot,
    panels,
    profile_plot,
    scan_plot,
    show_plot,
)

_TABLES = "_ssgsea_survival_tables"
_GROUPS = "_ssgsea_surv_grouping"
_COLORS = {"Low": "#377eb8", "Intermediate": "#4daf4a", "Rest": "#637897", "High": "#e41a1d"}


def _revision(*parts) -> str:
    return sha256(repr(parts).encode()).hexdigest()


def clear_survival():
    from .ssgsea_cox import clear_cox

    st.session_state.pop(_TABLES, None)
    st.session_state.pop(_GROUPS, None)
    clear_cox()


def _group_controls(scores, survival, scope):
    left, right = st.columns(2)
    if len(scores.columns) > 1:
        name = left.selectbox("Gene set", list(scores), persist_state="page", key="ssgsea_surv_gene_set")
    else:
        name = scores.columns[0]
        left.write(f"**{name}** · {scores.attrs['matched_genes'][name]} genes")
    method, options, ready = separation_controls(
        right, st, scope=_revision(scope, name), values=lambda: matched_scores(scores[name], survival).NES,
    )
    return (name, method, options), ready


def _elbow_preview(controls, values, unit, mode):
    """Preview distribution-only cutoffs. An unresolved draft must leave applied results intact."""
    try:
        thresholds, codes = elbow_partition(values, mode)
    except ValueError as error:
        controls.warning(str(error))
        return False
    counts = np.bincount(codes)
    groups = " · ".join(f"{name} {n:,} ({n / len(values):.1%})"
                        for name, n in zip(ELBOW_LABELS[mode], counts, strict=True))
    cutoffs = " and ".join(f"{value:.6g}" for value in thresholds)
    controls.caption(f"Preview · {unit} cutoff{'s' if len(thresholds) > 1 else ''} {cutoffs} · {groups}")
    return True


def separation_controls(selector, controls, *, scope, values, unit="NES"):
    """Keep the original cutoffs while the two views use independent widget state."""
    gene = unit == "Expression"
    key = "gene_surv" if gene else "ssgsea_surv"
    method = selector.selectbox("Separation method", [
        "Automatic", ELBOW, "Median", "Single percentile", "Two percentiles", f"{unit} cutoff",
    ], format_func=lambda label: "Automatic (Log-rank)" if label == "Automatic" else label,
       persist_state="page", key=f"{key}_method")
    options = {}
    ready = True
    if method == "Automatic":
        limits, step = controls.columns([2, 1])
        options["interval"] = limits.slider("Percentile range", 5, 95, (10, 90), persist_state="page", key=f"{key}_range")
        population = len(values())
        default = default_scan_step(population)
        default_key, widget = f"_{key}_default_step", f"{key}_step"
        # Keep a manual choice across reruns but reset when the sample-size class changes.
        if st.session_state.get(default_key) != default:
            st.session_state[default_key] = default
            st.session_state[widget] = default
        options["step"] = step.selectbox(
            "Step", [1, 5, 10], persist_state="page", key=widget,
            help="Step in percentile points. Changing this can change the selected cutoff and BH-adjusted p-values.",
        )
        start, stop = options["interval"]
        tested = len(range(start, stop + 1, options["step"]))
        message = f"{population:,} samples · {tested} candidate percentile{'s' if tested != 1 else ''}. "
        if default == 5:
            message += "Large cohort. Step 5 is the default. Choose 1 for the full grid. "
        st.caption(message + "Exploratory analysis. The smallest raw log-rank p-value selects the cutoff on this cohort.")
    elif method == ELBOW:
        population = "all finite expression values" if gene else "finite NES values with a valid endpoint"
        mode = options["elbow_mode"] = controls.selectbox(
            "Elbow mode", list(ELBOW_LABELS), key=f"{key}_elbow_mode", persist_state="page",
            help=(f"Find bends in the ordered distribution of {population}. Each group needs at least "
                  "5 samples and 10% of this population. Ties at a cutoff stay in the higher interval."),
        )
        controls.caption("Elbows mark changes in the distribution. Survival outcomes do not select the cutoffs.")
        ready = _elbow_preview(controls, values(), unit, mode)
    elif method == "Single percentile":
        options["percentile"] = controls.slider("Percentile", 10, 90, 50, persist_state="page", key=f"{key}_percentile")
    elif method == "Two percentiles":
        options["limits"] = controls.slider(
            "Lower and upper percentiles", 10, 90, (33, 66), persist_state="page", key=f"{key}_limits",
        )
    elif method == f"{unit} cutoff":
        measured = values()
        step = 0.01
        if gene and not measured.empty:
            span = float(measured.max()) - float(measured.min())
            if 0 < span < 1:
                step = span / 100
        options["cutoff"] = controls.number_input(
            method, value=float(measured.median()) if not measured.empty else 0.0,
            format="%.12g" if gene else "%.8f", step=step, persist_state="page", key=f"{key}_cutoff_{scope}",
            help=("The initial cutoff is the median of all finite expression values in the selection."
                  if gene else "The initial cutoff is the median NES among samples with a valid endpoint."),
        )
    if method == "Two percentiles" or options.get("elbow_mode") == BOTH:
        options["exclude"] = controls.toggle(
            "Exclude Intermediate from survival analyses", persist_state="page", key=f"{key}_exclude",
            help=("Keep these points on both profiles but omit them from Kaplan–Meier, survival tables and Cox."
                  if gene else "Remove this group from Kaplan–Meier, survival tables, the heatmap and the Cox model."),
        )
    return method, options, ready


@cache_analysis_data(max_entries=1)
def _applied_groups(revision, name, method, options, _scores, _survival):
    return group_scores(_scores[name], _survival, method, **options)


def _grouping(data, scores, scope):
    st.subheader("Survival groups", anchor=False)
    draft, ready = _group_controls(scores, data.survival, scope)
    if st.button("Apply grouping", type="primary", key="ssgsea_surv_apply", disabled=not ready):
        if st.session_state.get(_GROUPS) != (scope, draft):
            clear_survival()
        st.session_state[_GROUPS] = scope, draft
    if _GROUPS not in st.session_state:
        return None
    _, applied = st.session_state[_GROUPS]
    name, method, options = applied
    if draft != applied:
        st.info("Apply grouping to update the results and downloads. The last applied groups are shown below."
                if ready else "Results and downloads still use the last applied groups.")
    revision = _revision(scope, applied)
    try:
        thresholds = {key: value for key, value in options.items() if key != "exclude"}
        result = _applied_groups(scope, name, method, thresholds, scores, data.survival)
        if options.get("exclude"):
            result = result.exclude_intermediate()
    except ValueError as error:
        st.warning(str(error))
        return None
    return name, method, options, result, revision


def group_summary(name, method, result, exclude, *, endpoint=None, actions=None):
    profile = result.profile
    unit = "Expression" if endpoint is not None else "NES"
    cutoffs = " and ".join(f"{number:.6g}" for number in result.thresholds)
    label = f"{method} · {result.elbow_mode}" if result.elbow_mode else method
    if result.scan is not None:
        best = result.scan.loc[result.scan.P_Value.idxmin()]
        label = f"Automatic · percentile {best.Threshold_Percentage:g} · {len(result.scan)} tested · exploratory"
    if result.fallback:
        st.warning(result.fallback)
        label = "Automatic · fallback"
    st.write(f"**{name}** · {label} · {unit} cutoff{'s' if len(result.thresholds) > 1 else ''} {cutoffs}")
    active = [group for group in _COLORS if profile.Cluster.eq(group).any()]
    for panel, group in zip(st.columns(len(active)), active, strict=True):
        subset = profile.loc[profile.Cluster.eq(group)]
        with panel.container(border=True):
            if endpoint is not None:
                with_endpoint = subset.loc[valid_endpoint(subset)]
                st.markdown(f"**{group}**  \n{len(subset):,} grouped · {len(with_endpoint):,} with {endpoint}"
                            f"  \n{int(with_endpoint.Status.sum()):,} events")
            else:
                st.markdown(f"**{group}**  \n{len(subset):,} samples  \n{int(subset.Status.sum()):,} events")
            if group == "Intermediate" and exclude:
                st.caption("Excluded")
    palette = {group: _COLORS[group] for group in active}
    if actions is not None:
        with actions:
            return group_color_settings(palette, scope="gene")
    return group_color_settings(palette)


def show_profiles(profile, thresholds, colors, exclude, *, scope="ssgsea", elbow=False):
    from .analysis_tabs import _analysis_errors

    unit = "Expression" if scope == "gene" else "NES"
    label = unit.lower() if scope == "gene" else unit
    st.subheader(f"{unit} by sample and applied cutoffs", anchor=False)
    ordered, jitter = panels(minimum=390)
    with ordered, _analysis_errors(f"Ordered {label} profile"):
        st.markdown(f"**Ordered {label} profile**")
        show_plot(profile_plot(profile, thresholds, colors, exclude, elbow=elbow), "profile",
                  exporter=export_profile, scope=scope)
    with jitter, _analysis_errors(f"Jittered {label} scatter"):
        st.markdown(f"**Jittered {label} scatter**")
        show_plot(jitter_plot(profile, thresholds, colors, exclude), "profile_jitter", exporter=export_profile,
                  scope=scope)


def show_threshold_scan(result, *, endpoint=None):
    from .analysis_tabs import _analysis_errors

    if result.scan is not None:
        gene = endpoint is not None
        st.subheader("Raw and BH-adjusted p-values by cutoff", anchor=False)
        st.caption((f"{endpoint} · " if gene else "")
                   + f"BH correction covers all {len(result.scan)} tested percentiles. "
                   "The yellow point marks the first minimum raw log-rank p-value. "
                   "Cutoff selection is exploratory. The Kaplan–Meier panel reports a separate Cox Wald p-value.")
        with _analysis_errors("Automatic threshold scan"):
            show_plot(scan_plot(result.scan, unit="Expression" if gene else "NES"),
                      "threshold_scan", scope="gene" if gene else "ssgsea")
        with st.expander("Threshold scan table"):
            model = "unpenalized" if gene else "penalized"
            st.caption(f"HR compares High with Low using the {model} Cox model for the scan.")
            st.dataframe(result.scan, hide_index=True, width="stretch")
    elif result.fallback:
        st.caption("No scan p-values are available for the fallback cutoff.")
    elif endpoint is None:
        st.caption("This method does not scan cutoffs. BH-adjusted p-values are available with Automatic grouping.")


def add_cutoffs(table, result, options):
    """Keep the applied grid in Standard and Full exports, including single-point scans."""
    if result.elbow_mode:
        table["Cutoff mode"] = result.elbow_mode
    for position, cutoff in enumerate(result.thresholds, 1):
        table[f"Cutoff {position}"] = cutoff
    if result.scan is not None:
        grid = result.scan.Threshold_Percentage
        table["Cutoff first percentile"] = grid.iat[0]
        table["Cutoff last percentile"] = grid.iat[-1]
        table["Cutoff step"] = grid.iat[1] - grid.iat[0] if len(grid) > 1 else options.get("step", 1)
        table["Cutoff tests"] = len(grid)
    if result.fallback:
        table["Fallback"] = result.fallback


def _sample_table(data, values, membership):
    """Expand the existing survival profile only for the open sample report.

    Keep the Full ZIP profile population intact while explaining earlier
    exclusions in the report on all sidebar-selected samples.
    """
    ids = data.expression.columns.rename("sample")
    table = membership.reindex(ids)
    for field in ("Gene set", "Endpoint", "Method", *[c for c in table if c.startswith("Cutoff ")]):
        table[field] = membership[field].iat[0]
    table["NES"] = values
    table[["Time", "Status"]] = data.survival.reindex(ids)[["Time", "Status"]]
    table["Grouped"] = ids.isin(membership.index)
    table["Valid endpoint"] = valid_endpoint(table)
    table["Included"] = ids.isin(membership.index[membership.Included])
    table["Exclusion"] = np.select(
        [~ids.isin(values.index), ~np.isfinite(table.NES), ~table["Valid endpoint"], ~table.Included],
        ["Not scored", "Missing or non-finite NES", f"Missing or invalid {data.endpoint} time or status",
         "Intermediate excluded"], default="",
    )
    if "Cox included" in table:
        add_cox_membership(table, membership.index[membership["Cox included"]])
    return table


def _publish_survival(tables, data, exports, *, active):
    note = finder_note(exports, data.cohort, f"{data.endpoint} Status (event)")
    if note and active:
        st.warning(note)
    # Attach provenance to the published result only. A different gene source
    # can lead to identical scores while no longer having the same history.
    for name, result in tables.items():
        exports[name] = (CsvResult(result.table.assign(Interpretation=note), index=result.index)
                         if note else result)
    return note


def _results(data, views, sets, scores, grouping, exports):
    from .analysis_tabs import _analysis_errors
    from .ssgsea_heatmap import render_survival_heatmap

    name, method, options, result, revision = grouping
    exclude = options.get("exclude", False)
    membership = result.profile.assign(Included=result.profile.index.isin(result.rows.index))
    membership["Exclusion"] = np.where(membership.Included, "", "Intermediate excluded")
    membership.insert(0, "Gene set", name)
    membership.insert(1, "Endpoint", data.endpoint)
    membership.insert(2, "Method", method)
    add_cutoffs(membership, result, options)
    exports["ssgsea_groups.csv"] = CsvResult(membership)
    if result.scan is not None:
        exports["ssgsea_threshold_scan.csv"] = CsvResult(result.scan, index=False)
    colors = group_summary(name, method, result, exclude)
    if len(result.profile) < len(scores):
        st.caption(f"{len(scores) - len(result.profile):,} of {len(scores):,} scored samples lack "
                   "a valid endpoint or a finite score for this gene set.")
    show_profiles(result.profile, result.thresholds, colors, exclude, elbow=method == ELBOW)

    km, heatmap = panels(minimum=390)
    with km, _analysis_errors("Kaplan–Meier"):
        from .ssgsea_km import render_km

        render_km(result.rows, {k: v for k, v in colors.items() if k in set(result.rows.Cluster)},
                  data.endpoint, exports)
    with heatmap, _analysis_errors("Expression heatmap"):
        render_survival_heatmap(data, sets[name], scores.index, result.rows.Cluster,
                                views.heatmap_annotations, colors, views.cancer_type)

    show_threshold_scan(result)
    with _analysis_errors("Multivariable Cox model"):
        from .ssgsea_cox import render_cox

        complete = render_cox(data, result.rows, revision, exports)
        add_cox_membership(membership, complete)


def render_survival(data, views, sets, scores, revision, exports, *, active, controls):
    """Keep only the latest valid tables while this view is hidden."""
    scope = _revision(revision, data.endpoint, _content_key(data.survival))
    if st.session_state.get(_GROUPS, (None,))[0] != scope:
        clear_survival()
    if not active:
        snapshot = st.session_state.get(_TABLES)
        if snapshot is None or not data.cache_token:
            return
        saved, tables, covariates = snapshot
        if monotonic() - saved >= ML_CACHE_TTL_SECONDS:
            clear_survival()
            return
        restore_survival_tables("ssgsea", tables, data, covariates)
        _publish_survival(tables, data, exports, active=False)
        return

    st.session_state.pop(_TABLES, None)
    with controls:
        matched = int(valid_endpoint(data.survival.reindex(scores.index)).sum())
        if matched < 2:
            clear_survival()
            st.warning("At least two scored samples with a valid endpoint are needed to form survival groups.")
            return
        grouping = _grouping(data, scores, scope)
        if matched < len(scores):
            st.info(f"{matched:,} of {len(scores):,} scored samples have a valid {data.endpoint} endpoint. "
                    "Only samples with an endpoint and a finite score enter survival grouping.")
        else:
            st.caption(f"{data.endpoint} · {matched:,} of {len(scores):,} scored samples have a valid endpoint")
    if grouping is None:
        return
    tables = {}
    notice = st.container()
    _results(data, views, sets, scores, grouping, tables)
    with notice:
        note = _publish_survival(tables, data, exports, active=True)
    if data.cache_token:
        covariates = _content_key(data.annotations) if "ssgsea_cox.csv" in tables else None
        st.session_state[_TABLES] = monotonic(), tables, covariates
    membership = tables["ssgsea_groups.csv"].table
    values = scores[grouping[0]]
    counts = {
        "Selected samples": data.expression.shape[1], "Finite NES": np.isfinite(values).sum(),
        f"Valid {data.endpoint} endpoints": len(membership), "Survival eligible": membership.Included.sum(),
    }
    if "Cox included" in membership:
        counts["Complete Cox cases"] = membership["Cox included"].sum()

    def details():
        table = _sample_table(data, values, membership)
        return table.assign(Interpretation=note) if note else table

    sample_summary("ssgsea", counts, details,
                   caption="Grouping requires a finite score and a valid endpoint. Included marks survival rows before "
                           "Cox covariate filtering. Cox inclusion appears only after fitting a model.")
