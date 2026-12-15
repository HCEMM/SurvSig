"""On-demand clinical views. Neither selection changes the global test family."""

import numpy as np
import streamlit as st

from .analysis_data_cache import cache_analysis_data
from .ssgsea_plots import annotation_colors, group_color_settings, panels
from .statistics_clinical_figures import ranking_plot, sankey_counts, sankey_plot
from .statistics_plots import _figure, _page, _preview, _settings, _toolbar
from .statistics_session import _revision

_GRADIENTS = {
    "Blue to red": ("#8ECDE8", "#C32239"),
    "Blues": ("#9BDAEF", "#09376D"),
    "Teal to purple": ("#68C4BC", "#612780"),
    "Navy to orange": ("#19386A", "#DF6310"),
}


@cache_analysis_data(max_entries=4)
def _cached_counts(identity, _tracks):
    return sankey_counts(_tracks)


def _sankey_settings(key, height):
    options = {}

    def configure(control):
        options["opacity"] = control(st.slider, "opacity", "Link opacity", .42,
                                     min_value=.05, max_value=1., step=.01)
        options["labels"] = control(st.selectbox, "labels", "Node labels", "Auto",
                                    options=("Auto", "Name and n", "Name", "Hidden"))
        options["link_color"] = control(st.selectbox, "links", "Color links by", "Source",
                                        options=("Source", "Target"))

    style = _settings(key, height=height, extra=configure)
    return dict(style=style, **options)


def _sankey_colors(key, colors):
    # Distinct stage names keep identically named levels editable independently.
    palette = {f"{field} · {level}": color
               for field, stage in colors.items() for level, color in stage.items()}
    edited = group_color_settings(palette, "Sankey", scope=key)
    return {field: {level: edited[f"{field} · {level}"] for level in stage}
            for field, stage in colors.items()}


@st.fragment
def _sankey(labels, categorical, palette, name, detail):
    key = "statistics_sankey"
    with st.expander("Sankey diagram", expanded=True, key=key, on_change="rerun") as panel:
        if not panel.open:
            return
        if categorical.empty:
            st.info("A Sankey diagram needs at least one categorical annotation.")
            return
        fields = list(categorical)
        annotation = labels.attrs.get("sample_annotation")
        group_name = annotation or "Cluster"
        noun = "group" if annotation else "cluster"
        left, right = panels(minimum=175)
        first = left.selectbox("First annotation", fields, index=fields.index(name) if name in fields else 0,
                               key=f"{key}:first:{name}", persist_state="page")
        others = [field for field in fields if field != first]
        second = right.selectbox("Second annotation", others, index=None, placeholder="None",
                                 disabled=not others, key=f"{key}:second:{first}", persist_state="page")
        selected = [first, second] if second else [first]
        if len(palette) > 40 or any(categorical[c].nunique() > 40 for c in selected):
            st.info(f"Choose annotations and {noun}s with at most 40 levels per column for this diagram.")
            return
        if not second and first == name and detail is not None:
            counts = (detail.counts,)
        else:
            tracks = categorical.reindex(index=labels.index, columns=selected)
            tracks.insert(0, group_name, labels)
            counts = _cached_counts(_revision(tracks), tracks)
        n = int(counts[0].to_numpy().sum())
        if not n:
            st.info("No samples have both annotations. Change or clear the second annotation.")
            return
        colors = {group_name: {level: palette[level] for level in counts[0].index}}
        colors.update({field: annotation_colors(field, categorical[field].dropna()) for field in selected})
        preview = st.container()
        with _toolbar():
            height = max(420, 100 + 32 * max(max(table.shape) for table in counts))
            settings = _sankey_settings(key, height)
            colors = _sankey_colors(key, colors)
            _preview(preview, _figure(sankey_plot, *counts, colors=colors, **settings), key)
        population = "grouped" if annotation else "clustered"
        st.caption(f"{n:,} of {len(labels):,} {population} samples have all displayed annotations. "
                   "Width shows the number shared by adjacent groups." +
                   (f" The middle group pools all {noun}s." if second else ""))


@st.fragment
def _ranking(overview):
    key = "statistics_ranking"
    with st.expander("Association ranking", expanded=True, key=key, on_change="rerun") as panel:
        if not panel.open:
            return
        table = overview.dropna(subset=["Effect", "Effect size", "BH p"])
        if table.empty:
            st.info("No global test has both an effect estimate and an adjusted p-value.")
            return
        effects = table.Effect.unique().tolist()
        left, right = panels(minimum=150)
        bubble = left.selectbox("Ranking style", ("Bubble", "Bar"), key=f"{key}:style",
                                persist_state="page") == "Bubble"
        metric = right.selectbox("Effect measure", effects, disabled=len(effects) == 1,
                                 key=f"{key}:effect", persist_state="page")
        ranked = table.loc[table.Effect.eq(metric)].sort_values(
            "Effect size", ascending=False, key=np.abs, kind="stable",
        )
        page = _page(len(ranked), 12, "Variables to display and download", key)
        preview = st.container()
        with _toolbar():
            style = _settings(key, height=max(420, 180 + 32 * min(12, len(ranked))),
                              legend=True, markers=bubble, values=True, palettes=tuple(_GRADIENTS))
            low, high = _GRADIENTS[style.palette]
            colors = group_color_settings({"BH p = 1": low, "BH p ≤ 0.0001": high}, "BH p", scope=key)
            _preview(preview, _figure(ranking_plot, ranked.iloc[page], colors, bubble=bubble, style=style,
                                      max_n=int(ranked.N.max())), key)
        st.caption("Ordered by absolute effect. " +
                   ("Bubble area and row labels show" if bubble else "Row labels show") +
                   " observed sample counts. Colors use the original global BH adjustment.")


def render_clinical_extra(overview, labels, categorical, palette, name, detail):
    left, right = panels(minimum=420)
    with left:
        _sankey(labels, categorical, palette, name, detail)
    with right:
        _ranking(overview)
