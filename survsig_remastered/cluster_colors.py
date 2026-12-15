"""Shared cluster colors for a Streamlit analysis session."""

from collections.abc import Mapping
from dataclasses import dataclass
from itertools import cycle, islice

import pandas as pd
import streamlit as st
from plotly.colors import qualitative, unlabel_rgb

from .sample_grouping import MISSING_GROUP, current_annotation

_OVERRIDES = "_cluster_color_overrides"


@dataclass(frozen=True)
class ClusterColorEditor:
    axis: str
    fields: tuple[tuple[str, str, str], ...]


def _hex(color: str) -> str:
    if color.startswith("rgb("):
        return "#" + "".join(f"{int(channel):02X}" for channel in unlabel_rgb(color))
    return color.upper()


def default_cluster_palette(labels: pd.Series) -> dict[str, str]:
    groups = sorted(map(str, labels.dropna().unique()))
    numeric = pd.to_numeric(pd.Index(groups), errors="coerce")
    if numeric.notna().all():
        groups = [groups[index] for index in numeric.argsort(kind="stable")]
    colors = qualitative.Set1 if len(groups) <= 9 else (
        qualitative.Light24 + qualitative.Dark24 + qualitative.Alphabet
    )
    distinct = dict.fromkeys(map(_hex, colors))
    return dict(zip(groups, islice(cycle(distinct), len(groups)), strict=True))


def _field_key(axis: str, editor: str, label: str) -> str:
    if editor == "heatmap":
        track = "Cluster" if axis == "sample" else "Gene Cluster"
        return f"heatmap_annotation_color:{track!r}:{label!r}"
    return f"{editor}_cluster_color:{axis}:{label!r}"


def _palette_scope(axis):
    field = current_annotation() if axis == "sample" else None
    return f"annotation:{field}" if field else axis


def cluster_palette(labels: pd.Series, *, axis: str) -> dict[str, str]:
    scope = _palette_scope(axis)
    if scope != axis:
        from .heatmap_annotation_presets import CATEGORY_COLORS

        known = CATEGORY_COLORS.get(current_annotation(), {})
        missing = labels.eq(MISSING_GROUP).fillna(False)
        palette = default_cluster_palette(labels[~missing])
        palette = {key: _hex(known.get(key, color)) for key, color in palette.items()}
        if missing.any():
            palette[MISSING_GROUP] = "#A9A9AB"
    else:
        palette = default_cluster_palette(labels)
    overrides = st.session_state.setdefault(_OVERRIDES, {})
    if scope not in overrides:
        # Preserve colors already applied on the old Clustering heatmap.
        overrides[scope] = {
            label: _hex(color)
            for label, default in palette.items()
            if scope == "sample"
            and (color := st.session_state.get(_field_key(axis, "heatmap", label)))
            and _hex(color) != default
        }
    return {label: overrides[scope].get(label, color) for label, color in palette.items()}


def render_cluster_color_editor(
    panel, palette: Mapping[str, str], *, axis: str, editor: str, live: bool = False,
) -> ClusterColorEditor:
    if not palette:
        return ClusterColorEditor(axis, ())
    scope = _palette_scope(axis)
    columns = panel.columns(min(4, len(palette)))
    fields = []
    for column, (label, color) in zip(cycle(columns), palette.items()):
        key = _field_key(axis, editor, label)
        previous = st.session_state.get(key)
        default = color
        if previous is not None and _hex(previous) != color:
            # A keyed picker keeps its value in the browser. Push the mirror
            # update explicitly so both editors show the committed color.
            st.session_state[key] = color
            default = None
        field = label, key, color
        callback = {"on_change": commit_cluster_colors, "args": (ClusterColorEditor(scope, (field,)),)} if live else {}
        column.color_picker(label, value=default, key=key, **callback)
        fields.append(field)
    return ClusterColorEditor(scope, tuple(fields))


def commit_cluster_colors(*editors: ClusterColorEditor) -> None:
    """Commit edited colors before any of the plots render."""
    overrides = st.session_state.setdefault(_OVERRIDES, {})
    for editor in editors:
        colors = overrides.setdefault(editor.axis, {})
        for label, key, original in editor.fields:
            submitted = _hex(st.session_state.get(key, original))
            if submitted != original:
                colors[label] = submitted


def _reset_colors(axis: str) -> None:
    st.session_state[_OVERRIDES][axis] = {}


def cluster_color_menu(
    axis: str, palette: Mapping[str, str], *, label: str = "Group colors", editor: str = "scatter",
) -> None:
    """Recolor all linked views from either the scatter or survival fragment."""
    if not palette:
        return
    # A full rerun already has the current palette. A fragment rerun after
    # a color edit still holds the old palette and must refresh linked views.
    if cluster_palette(pd.Series(tuple(palette)), axis=axis) != palette:
        st.rerun()
    scope = axis if editor == "scatter" else f"{editor}:{axis}"
    with st.popover(label, icon=":material/palette:", key=f"cluster_colors:{scope}"):
        st.caption("Shared by the scatter plot, heatmaps and survival plot." if axis == "sample"
                   else "Shared with the heatmaps.")
        shown = palette
        if len(palette) > 8:
            group = st.selectbox("Group", tuple(palette), key=f"{editor}_color_group:{axis}")
            shown = {group: palette[group]}
        render_cluster_color_editor(st, shown, axis=axis, editor=editor, live=True)
        st.button("Reset group colors", icon=":material/restart_alt:", type="tertiary",
                  key=f"cluster_colors_reset:{scope}", on_click=_reset_colors, args=(_palette_scope(axis),))

