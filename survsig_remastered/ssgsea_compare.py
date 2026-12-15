"""Shared comparison controls, scans and figures, with scored Y for ssGSEA."""

from dataclasses import dataclass
from functools import partial
from time import monotonic
from urllib.parse import quote

import numpy as np
import pandas as pd
import streamlit as st

from . import correlation
from .analysis_data_cache import cache_analysis_data
from .analysis_tabs import _analysis_errors
from .cache_policy import ML_CACHE_TTL_SECONDS
from .numerical_cache import NumericalCache, _content_key
from .results_export import CsvResult, DeferredCsvResult
from .sample_processing import finder_note
from .ssgsea_compare_plots import export_figure, group_plot, scatter_plot
from .ssgsea_plots import (
    follow_annotation,
    group_color_settings,
    group_labels,
    group_palette,
    panels,
    sample_track,
    sample_tracks,
    show_plot,
)

_GENE = "Gene expression"
_SET = "Scored gene set"
_MONO = "Monochrome"
_CLUSTER = "Sample cluster"
_SELECTION = "_ssgsea_compare_selection"
_SCAN = "_ssgsea_compare_active_scan"
_CACHE = "_compare_ranking_cache"
_METHODS = ("Spearman", "Pearson")
_LUNG = ("Histology", "NAPY", "NE", "EMT", "TNM", "TNM_Stage", "Histopathology",
         "Molecular_clusters", "UICC Stage", "UICC stage", "UICC", "Tumor_Stage")
_TCGA = ("ST-Selected", "ST-Other", "ST-other", "Hist. Grade", "Hist.Grade", "Hist. Type",
         "Hist.Type", "Clinical Stage", "AJCC Stage", "ST-mRNA", "ST-protein", "Gender")


@dataclass(frozen=True)
class Comparison:
    y: str
    kind: str
    x: str
    method: str
    scan_method: str
    field: str
    fixed_axis: str = "Y"
    units: tuple[str, str] | None = None
    sample_annotation: str | None = None

    @property
    def scope(self):
        return "gene" if self.fixed_axis == "X" else "ssgsea"

    @property
    def candidate_axis(self):
        return "Y" if self.fixed_axis == "X" else "X"

    @property
    def target(self):
        return self.x if self.fixed_axis == "X" else self.y

    @property
    def partner_key(self):
        if self.fixed_axis == "X":
            return "gene_compare_y"
        return "ssgsea_compare_gene" if self.kind == _GENE else "ssgsea_compare_set"

    @property
    def titles(self):
        if self.units is not None:
            return f"{self.x} · {self.units[0]}", f"{self.y} · {self.units[1]}"
        unit = "expression" if self.kind == _GENE else "NES"
        return f"{self.x} · {unit}", f"{self.y} · NES"


def _tracks(views, samples, ids):
    tracks = views.heatmap_annotations.drop(
        columns=["Time", "Status", "Sample ID", _MONO, _CLUSTER], errors="ignore",
    )
    return sample_tracks(tracks, samples, ids)


def _choose(panel, label, options, key, *, default=None):
    if st.session_state.get(key) not in options:
        st.session_state.pop(key, None)
    return panel.selectbox(label, options, index=options.index(default) if default in options else 0,
                           key=key, persist_state="page")


def _controls(data, scores, tracks):
    st.subheader("Compare scores", anchor=False)
    names = list(scores)
    first, second, third = panels(3, minimum=196)
    if len(names) > 1:
        y = _choose(first, "Y · Scored gene set", names, "ssgsea_compare_y")
        kind = _choose(second, "X · Measure", [_GENE, _SET], "ssgsea_compare_type")
    else:
        y, kind = names[0], _GENE
        first.markdown(f"**Y · {y}**  \nNormalized enrichment score")
        second.markdown("**X · Gene expression**  \nScore another set to compare two sets.")
    if kind == _GENE:
        x = _choose(third, "X · Gene", data.expression.index.tolist(), "ssgsea_compare_gene", default="TP53")
        third.caption(f"[View gene on GeneCards ↗](https://www.genecards.org/Search/Keyword?queryString={quote(x)})")
    else:
        x = _choose(third, "X · Scored gene set", [n for n in names if n != y], "ssgsea_compare_set")

    target = f"all genes ({len(data.expression):,})" if kind == _GENE else f"other sets ({len(names)-1})"
    return comparison_controls(data, tracks, x, y, kind, f"Compare {target}")


def comparison_controls(data, tracks, x, y, kind, button_label, *, fixed_axis="Y"):
    """Keep statistical defaults shared and widget state local to each tab."""
    scope = "gene" if fixed_axis == "X" else "ssgsea"
    prefix = f"{scope}_compare"
    method_panel, fields, action = panels(3, minimum=224, alignment="bottom")
    method = _choose(method_panel, "Correlation method", _METHODS, f"{prefix}_method")
    available = [field for field in tracks if group_labels(tracks[field]).nunique() > 1]
    priorities = _TCGA if data.cohort == "TCGA" else _LUNG
    default = next((name for name in priorities if name in available), None)
    annotation = follow_annotation(f"{prefix}_field", tracks)
    if annotation in available:
        default = annotation
    elif scope == "gene" and st.session_state.get(f"{prefix}_field") == _CLUSTER and _CLUSTER not in available:
        default = _MONO
    field = _choose(fields, "Group by / Color by", [*available, _MONO], f"{prefix}_field", default=default)
    scan = action.button(button_label, key=f"{prefix}_scan", type="primary", width="stretch")
    units = None
    with st.container(horizontal=True):
        with st.popover("Scan and plot settings", icon=":material/tune:", key=f"{prefix}_settings"):
            scan_method = _choose(st, "Scan method", ["Same as pair", *_METHODS], f"{prefix}_scan_method")
            if scan_method == "Same as pair":
                scan_method = method
            trend = st.toggle("Linear trend", value=True, key=f"{prefix}_trend", persist_state="page",
                              help="Least-squares line on the displayed values, also when using Spearman ranks.")
            if field != _MONO:
                _choose(st, "Significance stars", ["Raw p", "BH-adjusted p", "Off"], f"{prefix}_stars")
        categories = group_labels(tracks[field]) if field != _MONO else None
        defaults = group_palette(field, categories) if categories is not None else {_MONO: "#00AAF0"}
        palette = group_color_settings(defaults, field, scope=scope)
        if fixed_axis == "X":
            z = st.toggle("Z-score display", key=f"{prefix}_zscore", persist_state="page",
                          help="Standardize each gene across its finite values in the selected cohort. "
                               "Survival uses original expression.")
            units = ("Expression Z-score" if z else "Expression",) * 2
    choice = Comparison(y, kind, x, method, scan_method, field, fixed_axis, units,
                        annotation if field == annotation else None)
    return choice, scan, trend, categories, palette


def _rank(frame, target, method, *, candidate_axis="X", exclude=None):
    table = correlation.scan_correlations(frame, target, method, exclude=exclude)
    valid = table.dropna(subset=["P_Value"]).rename_axis(candidate_axis).reset_index()
    return valid.sort_values(["P_Value", candidate_axis], ignore_index=True), len(table)


def _scan(data, scores, revision, choice, requested):
    key = ("compare-v1", revision, choice.y, choice.kind, choice.scan_method)

    def calculate():
        if choice.kind == _GENE:
            return _rank(data.expression, scores[choice.y], choice.scan_method)
        return _rank(scores.T, scores[choice.y], choice.scan_method, exclude=choice.y)

    return cached_scan(_SCAN, key, requested, data.cache_token, calculate)


def cached_scan(active_key, key, requested, cache_token, calculate):
    """Share one ranking budget across tabs. Read only on ordinary reruns."""
    if not cache_token or st.session_state.get(active_key) != key:
        st.session_state.pop(active_key, None)
    if not requested and active_key not in st.session_state:
        return None
    if not cache_token:
        return calculate() if requested else None
    if _CACHE not in st.session_state:
        st.session_state[_CACHE] = NumericalCache(max_entries=4, max_bytes=32 * 1024**2)
    cache = st.session_state[_CACHE]
    if requested:
        st.session_state.pop(active_key, None)
        result = cache.fit(key, calculate, "Computing correlations and adjusting p-values…")
        st.session_state[active_key] = key
    else:
        result = cache.get(key)
        if result is None:
            st.session_state.pop(active_key, None)
    return result


@cache_analysis_data(max_entries=8)
def _paired_stats(identity, method, _pairs):
    return correlation.correlate(_pairs.X, _pairs.Y, method)


@cache_analysis_data(max_entries=8)
def _tests(identity, _values, _labels):
    return correlation.group_comparisons(_values, _labels)


def _sample_table(data, scores, choice, categories):
    x = data.expression.loc[choice.x] if choice.kind == _GENE else scores[choice.x]
    return paired_values(x, scores[choice.y], categories)


def paired_values(x, y, categories):
    """Keep exclusions on the original cohort rows, irrespective of grouping."""
    table = pd.DataFrame({
        "X": x.reindex(y.index).to_numpy(dtype=float, na_value=np.nan),
        "Y": y.to_numpy(dtype=float, na_value=np.nan),
    }, index=y.index.rename("Sample ID"))
    ok_x = np.isfinite(table.X)
    ok_y = np.isfinite(table.Y)
    table["Included"] = ok_x & ok_y
    table["Excluded reason"] = np.select(
        [~ok_x & ~ok_y, ~ok_x, ~ok_y], ["Non-finite X and Y", "Non-finite X", "Non-finite Y"], default=""
    )
    if categories is not None:
        table["Group"] = categories.fillna("Missing")
    return table


def _stats_columns():
    return {
        "P_Value": st.column_config.NumberColumn("Raw p", format="%.4g"),
        "P_Value_FDR": st.column_config.NumberColumn("BH-adjusted p", format="%.4g"),
        "Correlation": st.column_config.NumberColumn("Correlation", format="%.5f"),
    }


def _set_partner(key, value):
    st.session_state[key] = value


def _use_uncached(key, x_key, names):
    rows = st.session_state[key]["selection"]["rows"]
    if rows and 0 <= rows[0] < len(names):
        _set_partner(x_key, names[rows[0]])


def _show_rank(choice, ranking, revision, reusable):
    table, total = ranking
    valid = len(table)
    st.markdown(f"**{choice.scan_method} ranking · {choice.target}**")
    st.caption(f"{total:,} candidates · {valid:,} valid tests in BH correction · {total-valid:,} skipped")
    if not valid:
        st.info("No estimable correlations for these samples.")
        return
    shown = table.head(1000) if choice.kind == _GENE else table
    if len(shown) < valid:
        st.caption("First 1,000 by raw p. Export results includes all valid tests.")
    key = f"{choice.scope}_compare_rank:{revision}:{choice.kind}:{choice.target}:{choice.scan_method}"
    if not reusable and choice.fixed_axis == "X":
        st.caption("This dataset has no cache key. Using a row closes the ranking.")
        _uncached_partner(shown, key, choice)
        return
    _rank_picker(shown, key, choice, reusable)


@st.fragment
def _uncached_partner(shown, key, choice):
    """Keep transient rows visible through selection without caching an unverified scan."""
    if _rank_picker(shown, key, choice, True):
        st.rerun()


def _rank_picker(shown, key, choice, reusable):
    action = "rerun"
    if not reusable:
        st.caption("Select a row to set X. This dataset has no cache key, so the ranking closes on selection.")
        action = partial(_use_uncached, key, choice.partner_key, tuple(shown.X))
    event = st.dataframe(shown, height=345, width="stretch", hide_index=True, column_config=_stats_columns(),
                         on_select=action, selection_mode="single-row", key=key)
    if not reusable:
        return
    selected = event.selection.rows
    axis = choice.candidate_axis
    value = shown[axis].iat[selected[0]] if selected and 0 <= selected[0] < len(shown) else None
    return st.button(f"Use selected row as {axis}", disabled=value is None, key=f"{choice.scope}_compare_use_row",
                     on_click=_set_partner, args=(choice.partner_key, value))


def _distributions(choice, pairs, labels, palette, tests):
    prefix = f"{choice.scope}_compare"
    order = [] if labels is None else sorted(labels.unique(), key=lambda label: (label == "Missing", label))
    orders = [order, order]
    if len(order) > 1:
        with st.popover("Group order", icon=":material/sort:", key=f"{prefix}_order"):
            shared = st.toggle("Same order on both axes", value=True, key=f"{prefix}_shared",
                               persist_state="page")
            for i in range(1 if shared else 2):
                label = "Display first" if shared else ("X · Display first", "Y · Display first")[i]
                key = f"{prefix}_order_{choice.field}_{i}"
                if key in st.session_state and not set(st.session_state[key]).issubset(order):
                    st.session_state[key] = [item for item in st.session_state[key] if item in order]
                first = st.multiselect(label, order, key=key, persist_state="page")
                orders[i] = [*first, *(name for name in order if name not in first)]
            if shared:
                orders[1] = orders[0]
    significance = {"Raw p": "P_Value", "BH-adjusted p": "P_Value_FDR"}.get(
        st.session_state.get(f"{prefix}_stars", "Raw p")
    )
    for panel, axis, title, order_axis in zip(panels(), "XY", choice.titles, orders, strict=True):
        table = tests.get(axis, pd.DataFrame())
        with panel:
            st.markdown(f"**{axis} · {title}**")
            with _analysis_errors(f"{axis} distribution"):
                figure = group_plot(pairs[axis], title, labels, palette, order_axis, table, significance)
                show_plot(figure, f"compare_groups_{axis.lower()}", exporter=export_figure, scope=choice.scope)
            if not table.empty:
                st.caption(f"Two-sided Mann–Whitney · U for group 1 · BH over {len(table):,} pairs on {axis}")
                st.dataframe(table, hide_index=True, width="stretch", column_config=_stats_columns())


def _show_pair(choice, samples, pairs, sets, stats, adjusted, ranking, revision, trend, palette, tests, reusable):
    n, coefficient, p = stats
    omitted = len(samples) - n
    st.subheader("Correlation", anchor=False)
    labels = pairs.get("Group")
    left = st
    if ranking is not None:
        left, right = panels(minimum=375)
        with right:
            _show_rank(choice, ranking, revision, reusable)
    with left.container():
        st.markdown(f"**{n:,} paired samples**")
        if n:
            with _analysis_errors("Correlation scatter"):
                figure = scatter_plot(
                    pairs, *choice.titles, labels, palette, trend=trend and np.isfinite(p),
                    method=choice.method, coefficient=coefficient, p_value=p, adjusted=adjusted,
                )
                show_plot(figure, "compare_scatter", exporter=export_figure, scope=choice.scope)
        if not np.isfinite(p):
            minimum = 3 if choice.method == "Spearman" else 2
            constant = [axis for axis in "XY" if pairs[axis].nunique() == 1]
            if n < minimum:
                st.warning(f"{choice.method} needs at least {minimum} finite pairs for a two-sided p-value.")
            elif constant:
                st.warning(f"Correlation unavailable. Constant values on {' and '.join(constant)}.")
            else:
                st.warning("The correlation or its p-value could not be estimated for these pairs.")
    if omitted:
        st.caption(f"{omitted:,} samples lack finite X or Y values. See the sample table for exclusions.")
    if sets is not None and choice.kind == _GENE and choice.x in sets[choice.y]:
        st.caption(f"{choice.x} contributes to the {choice.y} score.")
    elif choice.kind == _SET:
        shared = len(set(sets[choice.y]).intersection(sets[choice.x]))
        st.caption(f"The two scored sets share {shared:,} genes.")
    if labels is not None:
        count = int(labels.eq("Missing").sum())
        if count:
            st.caption(f"{count:,} pairs without a group are shown in gray and omitted from group tests.")
    if n:
        _distributions(choice, pairs, labels, palette, tests)
    with st.expander("Paired sample values and exclusions"):
        st.caption(f"X · {choice.titles[0]}    /    Y · {choice.titles[1]}    /    {choice.field}")
        st.dataframe(samples, width="stretch")


@dataclass(frozen=True)
class _AppliedComparison:
    """One current set of CSVs per view, sharing the tables already used by Export."""
    revision: str
    choice: Comparison
    tables: dict[str, CsvResult | DeferredCsvResult]
    timestamp: float
    scan_generation: object | None


def _scan_generation(scope):
    cache = st.session_state.get(_CACHE)
    key = st.session_state.get(f"_{scope}_compare_active_scan")
    if key is not None and hasattr(cache, "generation"):
        return cache.generation(key)
    return None


def _publish_comparison(choice, tables, data, exports, *, active):
    note = finder_note(exports, data.cohort, choice.field) if choice.scope == "ssgsea" else ""
    if note and active:
        st.warning(note)
    for name, result in tables.items():
        # Finder selected genes by the clinical grouping, not the pair correlation.
        if note and "_groups_" in name:
            result = CsvResult(result.table.assign(Interpretation=note), index=False)
        exports[name] = result


def save_comparison(choice, revision, tables, data, exports):
    scope = choice.scope
    if data.cache_token:
        st.session_state[f"_{scope}_compare_selection"] = _AppliedComparison(
            revision, choice, tables, monotonic(), _scan_generation(scope),
        )
    _publish_comparison(choice, tables, data, exports, active=True)


def restore_comparison(scope, data, views, clusters, revision, exports, *, scores=None):
    """Reuse an unchanged hidden view without building inputs or deserializing its ranking."""
    prefix = f"{scope}_compare"
    key = f"_{prefix}_selection"
    saved = st.session_state.get(key)
    if saved is None:
        return
    if (not isinstance(saved, _AppliedComparison) or not data.cache_token or saved.revision != revision
            or monotonic() - saved.timestamp >= ML_CACHE_TTL_SECONDS):
        st.session_state.pop(key, None)
        st.session_state.pop(f"_{prefix}_active_scan", None)
        return
    choice = saved.choice
    tables = saved.tables.copy()
    samples_key = f"{prefix}_samples.csv"
    samples = tables[samples_key].table
    # Compare exactly the two selected profiles. Never re-key by the endpoint or
    # copy the entire annotation matrix just to validate the one grouping field.
    x = data.expression.loc[choice.x] if choice.kind == _GENE else scores[choice.x]
    y = data.expression.loc[choice.y] if scores is None else scores[choice.y]
    if (not y.index.equals(samples.index)
            or not np.array_equal(y.to_numpy(dtype=float, na_value=np.nan), samples.Y, equal_nan=True)
            or not np.array_equal(x.reindex(y.index).to_numpy(dtype=float, na_value=np.nan), samples.X,
                                  equal_nan=True)):
        st.session_state.pop(key, None)
        st.session_state.pop(f"_{prefix}_active_scan", None)
        return
    if "Group" in samples:
        if choice.field == _CLUSTER or choice.sample_annotation:
            source = sample_track(clusters, samples.index)
            if source is not None and source.name != choice.field:
                source = None
        else:
            source = views.heatmap_annotations.get(choice.field)
        if (source is None
                or not samples.Group.equals(group_labels(source.reindex(samples.index)).fillna("Missing"))):
            # Obsolete groups invalidate the U tests. The correlation is still valid.
            tables[samples_key] = CsvResult(samples.drop(columns="Group").assign(Group_by=_MONO))
            for axis in "xy":
                tables.pop(f"{prefix}_groups_{axis}.csv", None)
    if f"{prefix}_scan.csv" in tables:
        generation = _scan_generation(scope)
        if generation is None or generation is not saved.scan_generation:
            st.session_state.pop(f"_{prefix}_active_scan", None)
            tables.pop(f"{prefix}_scan.csv")
            pair_key = f"{prefix}_pair.csv"
            pair = tables[pair_key].table.drop(columns=["P_Value_FDR", "BH_tests"], errors="ignore")
            tables[pair_key] = CsvResult(pair, index=False)
    if len(tables) != len(saved.tables) or tables[samples_key] is not saved.tables[samples_key]:
        st.session_state[key] = _AppliedComparison(revision, choice, tables, saved.timestamp, saved.scan_generation)
    _publish_comparison(choice, tables, data, exports, active=False)


def render_compare(data, views, clusters, sets, scores, revision, exports, *, active, controls):
    if not active:
        restore_comparison("ssgsea", data, views, clusters, revision, exports, scores=scores)
        return
    st.session_state.pop(_SELECTION, None)
    tracks = _tracks(views, clusters, scores.index)
    with controls:
        choice, requested, trend, categories, palette = _controls(data, scores, tracks)

    ranking = None
    with _analysis_errors("Correlation scan"):
        ranking = _scan(data, scores, revision, choice, requested)
    samples = _sample_table(data, scores, choice, categories)
    pairs = samples.loc[samples.Included]
    stats, tests = comparison_statistics(choice, pairs, categories)
    tables = {}
    adjusted = export_comparison(choice, samples, stats, tests, ranking, tables)
    save_comparison(choice, revision, tables, data, exports)
    _show_pair(choice, samples, pairs, sets, stats, adjusted, ranking, revision, trend, palette, tests,
               reusable=bool(data.cache_token))


def comparison_statistics(choice, pairs, categories):
    """Run on original values only. Keep the two group-test families separate."""
    pair_key = (choice.x, choice.y, _content_key(pairs[["X", "Y"]]))
    stats = _paired_stats(pair_key, choice.method, pairs)
    tests = {}
    if categories is not None:
        labels = categories.loc[pairs.index]
        for axis in "XY":
            with _analysis_errors(f"{axis} group comparisons"):
                identity = _content_key(pd.DataFrame({"value": pairs[axis], "group": labels}))
                table = _tests(identity, pairs[axis], labels)
                if not table.empty:
                    tests[axis] = table
    return stats, tests


def export_comparison(choice, samples, stats, tests, ranking, exports):
    """Build fresh CSVs so that only a live, matching scan supplies a pair FDR."""
    prefix = f"{choice.scope}_compare"
    n, coefficient, p = stats
    adjusted = None
    if ranking is not None:
        ranked, total = ranking
        if not ranked.empty:
            target = {choice.fixed_axis: choice.target}
            export = partial(ranked.assign, **target, X_type=choice.kind, Method=choice.scan_method,
                             Candidates=total, BH_tests=len(ranked))
            exports[f"{prefix}_scan.csv"] = DeferredCsvResult(export, index=False)
            if choice.method == choice.scan_method:
                partner = choice.y if choice.fixed_axis == "X" else choice.x
                row = ranked.loc[ranked[choice.candidate_axis].eq(partner)]
                if not row.empty and row.N.iat[0] == n and np.isfinite(p):
                    adjusted = row.P_Value_FDR.iat[0]

    group = choice.field if "Group" in samples else _MONO
    context = {"X_type": choice.kind, "X_name": choice.x, "Y_name": choice.y, "Group_by": group}
    summary = {"X": choice.x, "X_type": choice.kind, "Y": choice.y, "Method": choice.method, "N": n,
               "Excluded": len(samples) - n, "Correlation": coefficient, "P_Value": p}
    if choice.units:
        context.update(X_display_unit=choice.units[0], Y_display_unit=choice.units[1])
        summary.update(X_display_unit=choice.units[0], Y_display_unit=choice.units[1])
    if adjusted is not None:
        summary.update(P_Value_FDR=adjusted, BH_tests=len(ranking[0]))
    exports[f"{prefix}_pair.csv"] = CsvResult(pd.DataFrame([summary]), index=False)
    exports[f"{prefix}_samples.csv"] = CsvResult(samples.assign(**context))
    for axis, table in tests.items():
        full = table.assign(**context, Axis=axis, BH_tests=len(table))
        exports[f"{prefix}_groups_{axis.lower()}.csv"] = CsvResult(full, index=False)
    return adjusted
