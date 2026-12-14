"""Single-gene survival on the globally selected samples and the active endpoint."""

from dataclasses import dataclass, replace
from time import monotonic

import numpy as np
import pandas as pd
import streamlit as st

from .cache_policy import ML_CACHE_TTL_SECONDS
from .cohort import CohortData
from .numerical_cache import _content_key
from .results_export import CsvResult
from .sample_processing import add_cox_membership, restore_survival_tables, sample_summary
from .ssgsea_groups import GroupResult, group_expression, valid_endpoint
from .ssgsea_survival import (
    _revision,
    add_cutoffs,
    group_summary,
    separation_controls,
    show_profiles,
    show_threshold_scan,
)

_GROUPS = "_gene_surv_grouping"
_TABLES = "_gene_survival_tables"


@dataclass(frozen=True)
class _Applied:
    source: str
    endpoint: str
    method: str
    options: dict
    result: GroupResult
    created: float


def survival_available(data: CohortData) -> bool:
    """Keep the original eight-sample gates, including the TCGA annotation check."""
    clinical = data.annotations if data.cohort == "TCGA" else data.survival
    return len(data.expression.columns) >= 8 and len(clinical) >= 8 and int(valid_endpoint(data.survival).sum()) >= 2


def clear_gene_survival() -> None:
    from .ssgsea_cox import clear_cox

    st.session_state.pop(_GROUPS, None)
    st.session_state.pop(_TABLES, None)
    clear_cox(scope="gene")


def _restore_tables(data, exports):
    """Retain valid downloads without rebuilding any hidden plots or fitting models."""
    snapshot = st.session_state.get(_TABLES)
    if snapshot is None or not data.cache_token:
        return
    tables, annotations = snapshot
    exports.update(restore_survival_tables("gene", tables, data, annotations))


def _manual_endpoint(applied: _Applied, survival: pd.DataFrame, endpoint: str) -> _Applied:
    """Keep applied expression thresholds and assignments when only the endpoint changes."""
    result = applied.result
    profile = result.profile.assign(Time=survival.Time, Status=survival.Status)
    rows = profile.loc[valid_endpoint(profile), ["Time", "Status", "Cluster"]].astype({"Status": int})
    return replace(applied, endpoint=endpoint, result=replace(result, profile=profile, rows=rows))


def _grouping(data, gene, source, endpoint, applied):
    st.subheader("Survival groups", anchor=False)
    values = data.expression.loc[gene]
    choice, controls = st.columns([1, 2])
    method, options, ready = separation_controls(
        choice, controls, scope=source, values=lambda: values[np.isfinite(values)], unit="Expression",
    )
    actions = st.container(horizontal=True, vertical_alignment="center")
    if actions.button("Apply grouping", type="primary", key="gene_surv_apply", disabled=not ready):
        if applied is None or (applied.method, applied.options) != (method, options):
            clear_gene_survival()
            # Intermediate changes only the analysis mask, never the cutoff population.
            thresholds = {k: v for k, v in options.items() if k != "exclude"}
            if (applied is not None and applied.method == method
                    and thresholds == {k: v for k, v in applied.options.items() if k != "exclude"}):
                result = applied.result
            else:
                try:
                    result = group_expression(values, data.survival, method, endpoint=data.endpoint, **thresholds)
                except ValueError as error:
                    st.warning(str(error))
                    return None, actions
            applied = _Applied(source, endpoint, method, options, result, monotonic())
            st.session_state[_GROUPS] = applied
    elif applied is not None and (applied.method, applied.options) != (method, options):
        st.info("Apply grouping to update the results and downloads. The last applied groups are shown below."
                if ready else "Results and downloads still use the last applied groups.")
    return applied, actions


def _membership(data, gene, method, result, options):
    """Give each globally selected sample one reason for exclusion, in filtering order."""
    table = data.expression.loc[gene].rename("Expression").to_frame().rename_axis("sample")
    table = table.join(data.survival, how="left", sort=False)
    table.insert(0, "Gene", gene)
    table.insert(1, "Endpoint", data.endpoint)
    table.insert(2, "Method", method)
    add_cutoffs(table, result, options)
    table["Cluster"] = result.profile.Cluster
    table["Grouped"] = table.Cluster.notna()
    table["Valid endpoint"] = valid_endpoint(table)
    table["Included"] = table.index.isin(result.rows.index)
    table["Exclusion"] = np.select(
        [~table.Grouped, ~table["Valid endpoint"], ~table.Included],
        ["Missing or non-finite expression", f"Missing or invalid {data.endpoint} time or status",
         "Intermediate excluded"], default="",
    )
    return table


def _sample_info(membership, endpoint, *, plot):
    selected = len(membership)
    grouped = int(membership.Grouped.sum())
    valid = int((membership.Grouped & membership["Valid endpoint"]).sum())
    included = int(membership.Included.sum())
    if selected == included:
        return
    reasons = []
    if selected != grouped:
        reasons.append(f"Expression is missing or non-finite for {selected - grouped:,} of {selected:,} selected samples.")
    if grouped != valid:
        if grouped - valid == 1:
            reasons.append(f"1 sample lacks a valid {endpoint} time or status but contributes to the cutoffs.")
        else:
            reasons.append(f"{grouped - valid:,} samples lack a valid {endpoint} time or status "
                           "but contribute to the cutoffs.")
    if valid != included:
        verb = "was" if valid - included == 1 else "were"
        reasons.append(f"{valid - included:,} of the {valid:,} samples with a valid endpoint "
                       f"{verb} excluded as Intermediate.")
    target = f"The {endpoint} plot includes {included:,}." if plot else f"Eligible for {endpoint} · {included:,}."
    st.info(f"Expression groups include {grouped:,} samples. {target} " + " ".join(reasons))


def _results(data, gene, applied, actions):
    from .analysis_tabs import _analysis_errors
    from .ssgsea_cox import render_cox
    from .ssgsea_km import render_km

    exclude = applied.options.get("exclude", False)
    result = applied.result.exclude_intermediate() if exclude else applied.result
    membership = _membership(data, gene, applied.method, result, applied.options)
    tables = {"gene_groups.csv": CsvResult(membership)}
    if result.scan is not None:
        tables["gene_threshold_scan.csv"] = CsvResult(result.scan, index=False)
    colors = group_summary(gene, applied.method, result, exclude, endpoint=data.endpoint, actions=actions)
    profile = membership.loc[membership.Grouped]
    show_profiles(profile, result.thresholds, colors, exclude, scope="gene", elbow=bool(result.elbow_mode))
    groups = set(result.rows.Cluster)
    _sample_info(membership, data.endpoint, plot=len(groups) >= 2)
    if len(groups) < 2:
        st.warning(f"Kaplan–Meier and Cox require at least two groups with valid {data.endpoint} samples "
                   "after exclusions. Choose another cutoff or include Intermediate.")
    else:
        with _analysis_errors("Kaplan–Meier"):
            render_km(result.rows, {g: colors[g] for g in colors if g in groups},
                      data.endpoint, tables, scope="gene")
    show_threshold_scan(result, endpoint=data.endpoint)
    if len(groups) >= 2:
        revision = _revision(applied.source, applied.endpoint, applied.method, applied.options)
        with _analysis_errors("Multivariable Cox model"):
            complete = render_cox(data, result.rows, revision, tables, scope="gene")
            add_cox_membership(membership, complete)
    counts = {
        "Selected samples": len(membership), "Finite expression": membership.Grouped.sum(),
        f"Valid {data.endpoint} endpoints": (membership.Grouped & membership["Valid endpoint"]).sum(),
        "Survival eligible": membership.Included.sum(),
    }
    if "Cox included" in membership:
        counts["Complete Cox cases"] = membership["Cox included"].sum()
    sample_summary("single_gene", counts, membership,
                   caption="Expression groups use all finite measurements. Included marks survival rows before "
                           "Cox covariate filtering. Cox inclusion appears only after fitting a model.",
                   column_config={"Cluster": "Expression group"})
    return tables


def render_gene_survival(data: CohortData, gene: str, revision: str, exports: dict[str, CsvResult],
                         *, active: bool, controls=None):
    """Keep one applied grouping and model. Never rerun a hidden or expired scan."""
    applied = st.session_state.get(_GROUPS)
    if not active and applied is None:
        return
    endpoint = _revision(data.endpoint, _content_key(data.survival))
    if applied is not None:
        changed = applied.endpoint != endpoint
        if (applied.source != revision or monotonic() - applied.created >= ML_CACHE_TTL_SECONDS
                or (changed and applied.method == "Automatic")):
            clear_gene_survival()
            applied = None
        elif changed:
            from .ssgsea_cox import clear_cox

            clear_cox(scope="gene")
            st.session_state.pop(_TABLES, None)
            if active:
                applied = _manual_endpoint(applied, data.survival, endpoint)
                st.session_state[_GROUPS] = applied
    if not active:
        _restore_tables(data, exports)
        return

    st.session_state.pop(_TABLES, None)
    n = len(data.expression.columns)
    if not survival_available(data):
        if n < 8:
            st.warning("Gene Survival requires at least 8 selected samples.")
        elif data.cohort != "TCGA" and len(data.survival) < 8:
            st.warning("Gene Survival requires at least 8 selected samples with clinical records in this cohort.")
        else:
            st.warning(f"At least two samples with a valid {data.endpoint} endpoint are required.")
        return
    with controls if controls is not None else st.container():
        applied, actions = _grouping(data, gene, revision, endpoint, applied)
        if applied is None:
            measured = np.isfinite(data.expression.loc[gene])
            valid = int((measured & valid_endpoint(data.survival).reindex(measured.index, fill_value=False)).sum())
            if valid != n:
                st.info(f"All {measured.sum():,} finite measurements define the expression groups. "
                        f"{valid:,} samples also have a valid {data.endpoint} endpoint for survival analysis.")
            else:
                st.caption(f"{data.endpoint} · All {n:,} selected samples have a valid endpoint.")
            return
    tables = _results(data, gene, applied, actions)
    exports.update(tables)
    if data.cache_token:
        annotations = _content_key(data.annotations) if "gene_cox.csv" in tables else None
        st.session_state[_TABLES] = tables, annotations
