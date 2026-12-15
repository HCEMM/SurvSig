"""Live controls and render lifecycle for the Clustering expression heatmap."""

import logging
from collections.abc import Callable, Mapping
from dataclasses import replace
from contextlib import nullcontext
from functools import lru_cache, partial
from hashlib import file_digest, sha256
from pathlib import Path

import numpy as np
import pandas as pd
import streamlit as st

from .analysis_data_cache import cache_analysis_data
from .cluster_colors import cluster_color_menu, default_cluster_palette, render_cluster_color_editor
from .cluster_survival import (
    ClusterSurvivalPlot,
    cluster_survival_pdf,
    cluster_survival_png,
    normalize_survival_rows,
    prepare_cluster_survival_plot,
    render_cluster_survival_preview,
)
from .expression_heatmap import (
    ExpressionHeatmapStyle,
    ExpressionInputs,
    prepare_expression_inputs,
    render_expression_heatmap,
    render_expression_pdf,
)
from .heatmap_annotation_presets import (
    CATEGORY_COLORS,
    DEFAULT_CATEGORY_COLORS,
    DEFAULT_COHORT_TRACKS,
    DEFAULT_TCGA_TRACKS,
)
from .plot_download import display_preview, render_plot_downloads
from .survival_settings import survival_plot_settings
from .tilesig_expression import (
    DEFAULT_HEATMAP_APPEARANCE,
    MAX_SHOWN_GENE_LABELS,
    HeatmapAppearance,
    _row_label_style,
)

log = logging.getLogger(__name__)
_UNKNOWN_COLOR = "#A9A9AB"
_MISSING_PREFIXES = (
    "[not available]", "[not applicable]", "[not evaluated]", "[unknown]",
    "[discrepancy]", "nan",
)
_UNCOLORED_PREFIXES = (
    *_MISSING_PREFIXES, "ntl_m", "ntl_n", "ntl_t_stage", "ntl_gender",
    "ntl_tnm", "non_carci",
)
_EXPRESSION_COLORS = (
    ("Maximum", "top_color_hm", "#D60A0D"),
    ("Upper quartile", "middle_max_color_hm", "#79141F"),
    ("Midpoint", "middle_color_hm", "#F1F1F1"),
    ("Lower quartile", "middle_min_color_hm", "#62829E"),
    ("Minimum", "bot_color_hm", "#31336D"),
)
_EXPRESSION_PRESET = "heatmap_expression_palette"
_ORIGINAL_SURVSIG_PALETTE = "blue-white-red"
_ASPECT_RATIOS = {"Default": None, "1:1": 1., "4:3": 4/3, "3:2": 1.5, "16:9": 16/9, "2:1": 2., "3:4": .75}
_TEXT_ANGLES = (0, 45, 90, -45, -90)
_SURVIVAL_STATE = "_clustering_survival_render"


def file_fingerprint(path: str | Path) -> bytes:
    """Hash an artifact once for each filesystem revision."""
    path = Path(path).resolve()
    stat = path.stat()
    identity = stat.st_dev, stat.st_ino, stat.st_size, stat.st_mtime_ns, stat.st_ctime_ns
    return _fingerprint_file(path, identity)


@lru_cache(maxsize=32)
def _fingerprint_file(path: Path, _identity: tuple[int, ...]) -> bytes:
    with path.open("rb") as source:
        return file_digest(source, "sha256").digest()


@cache_analysis_data(max_entries=12)
def _expression_percentiles(revision: tuple, _matrix: pd.DataFrame) -> np.ndarray:
    values = _matrix.to_numpy(dtype=float, copy=False)
    finite = values[np.isfinite(values)]
    if not finite.size:
        raise ValueError("The expression matrix needs finite values for a color scale.")
    return np.percentile(finite, range(101))


@lru_cache(maxsize=1)
def _expression_palettes() -> dict[str, tuple[str, ...]]:
    from tilesig import heatmap_palettes

    named = heatmap_palettes()
    return {
        "garnet": named.pop("garnet"),
        _ORIGINAL_SURVSIG_PALETTE: ("#0000FF", "#B3B3FF", "#FFFFFF", "#FFB3B3", "#FF0000"),
        **named,
    }


def _fill_expression_color_pickers() -> None:
    selected = _expression_palettes().get(st.session_state[_EXPRESSION_PRESET])
    if selected is not None:
        for (_, key, _), color in zip(_EXPRESSION_COLORS, reversed(selected), strict=True):
            st.session_state[key] = color


def _reset_expression_heatmap(samples, genes, annotations):
    """Reset only the current heatmap and its annotations, keeping cluster labels and group colors."""
    # An attached browser can send its last value back if we only delete a widget key.
    defaults = vars(DEFAULT_HEATMAP_APPEARANCE).copy()
    defaults["split_gap"] = defaults.pop("split_gap_mm")
    defaults["gene_split_gap"] = defaults.pop("gene_split_gap_mm") or defaults["split_gap"]
    defaults["annotation_height"] = defaults.pop("annotation_height_mm") or 8.
    defaults.update(aspect_ratio="Default", custom_ratio=1., gene_title_rotation="Auto")
    for key in list(st.session_state):
        if (key.startswith("heatmap_annotation_color:") and key not in annotations
                and not key.startswith("heatmap_annotation_color:'Cluster':")):
            del st.session_state[key]
    st.session_state.update({
        **{f"heatmap_{name}": value for name, value in defaults.items()},
        **annotations,
        **{key: color for _, key, color in _EXPRESSION_COLORS},
        _EXPRESSION_PRESET: "garnet", "perc_setting": (1, 99),
        "hm_name": st.session_state["_heatmap_default_name"],
        "dendrogram_sample": samples <= 200, "dendrogram_gene": genes <= 400,
    })


def _show_expression_palette(panel) -> None:
    state = st.session_state
    palettes = _expression_palettes()
    if state.get(_EXPRESSION_PRESET) == "Original SurvSig (blue-white-red)":
        state[_EXPRESSION_PRESET] = _ORIGINAL_SURVSIG_PALETTE
        _fill_expression_color_pickers()
    if _EXPRESSION_PRESET not in state:
        colors = tuple(state.get(key, default).upper() for _, key, default in _EXPRESSION_COLORS)
        state[_EXPRESSION_PRESET] = next(
            (name for name, palette in palettes.items() if palette[::-1] == colors), "custom"
        )
    panel.selectbox(
        "Expression color preset", (*palettes, "custom"), key=_EXPRESSION_PRESET, persist_state="page",
        format_func=lambda name: "Custom" if name == "custom" else name,
        on_change=_fill_expression_color_pickers,
        help="Choose a preset to fill the five color pickers, or edit the colors individually.",
    )


def _mark_custom_expression_palette() -> None:
    state = st.session_state
    selected = _expression_palettes().get(state[_EXPRESSION_PRESET])
    colors = tuple(state.get(key, default).upper() for _, key, default in _EXPRESSION_COLORS)
    if selected is not None and selected[::-1] != colors:
        state[_EXPRESSION_PRESET] = "custom"


def _show_expression_controls(panel, percentiles, samples, genes):
    with panel:
        low, high = st.slider(
            "Expression percentile range", 0, 100, (1, 99), key="perc_setting", persist_state="page"
        )
        middle = (low + high) // 2
        is_zscore = st.session_state.get("z_score_toggle_heatmap_heatmap", True)
        if percentiles is not None:
            is_zscore = percentiles[0] < 0
            if is_zscore and percentiles[low] > 0:
                st.warning("The lower expression percentile is positive.")
            elif is_zscore and percentiles[high] < 0:
                st.warning("The upper expression percentile is negative.")
        title_default = "Z-Score" if is_zscore else "Exp(log2)"
        prior_default = st.session_state.get("_heatmap_default_name")
        if prior_default != title_default and st.session_state.get("hm_name") == prior_default:
            st.session_state["hm_name"] = title_default
        st.session_state["_heatmap_default_name"] = title_default
        title = st.text_input("Heatmap name", max_chars=20, key="hm_name", persist_state="page")
        colors = tuple(
            column.color_picker(
                label, value=None if key in st.session_state else default, key=key,
                on_change=_mark_custom_expression_palette, persist_state="page",
            ).upper()
            for column, (label, key, default) in zip(st.columns(5), _EXPRESSION_COLORS, strict=True)
        )
        first, second = st.columns(2)
        show_samples = first.toggle(
            "Sample dendrogram", key="dendrogram_sample", persist_state="page", value=samples <= 200
        )
        show_genes = second.toggle(
            "Gene dendrogram", key="dendrogram_gene", persist_state="page", value=genes <= 400
        )
    return (high, middle, low, *colors, title), (show_samples, show_genes)


def heatmap_layout_controls(
    panel, appearance: HeatmapAppearance, *, prefix: str, gene_count: int, sample_count: int,
    annotation_default=12., gene_rotation_default="Auto",
) -> HeatmapAppearance:
    """Keep the two expression plots' display settings independent of each other and their ordering."""
    layout = panel.expander("Layout and legends")
    fields = layout.grid(3, min_column_width=160)
    ratio = fields.cell().selectbox(
        "Heatmap aspect ratio", (*_ASPECT_RATIOS, "Custom"), key=f"{prefix}_aspect_ratio", persist_state="page",
        help="Width to height of the whole figure. Default keeps the original PNG and PDF dimensions.",
    )
    legends = fields.cell().selectbox(
        "Legend position", ("Auto", "Right", "Left", "Bottom", "Top"),
        key=f"{prefix}_legend_position", persist_state="page",
        disabled=not (appearance.annotation_legends or appearance.expression_legend),
        help="Place the legends around the heatmap. Auto allows more room for crowded labels.",
    )
    scale = fields.cell().selectbox(
        "Scale position", ("Above", "Below", "Left", "Right"),
        key=f"{prefix}_scale_position", persist_state="page",
        disabled=not (appearance.annotation_legends and appearance.expression_legend),
        help="Place the expression scale relative to the annotation legends.",
    )
    aspect = _ASPECT_RATIOS.get(ratio)
    if ratio == "Custom":
        aspect = layout.slider("Width / height", .67, 2.5, 1., .01,
                               key=f"{prefix}_custom_ratio", persist_state="page")

    text = panel.expander("Label sizes and rotation")
    sample_title = "Sample group" if appearance.sample_group_label else "Sample cluster"
    visibility = text.grid(2, min_column_width=160)
    modes = ("Auto", "Hide", "Show")
    gene_labels = visibility.cell().selectbox(
        "Gene labels", modes, index=modes.index(appearance.gene_labels),
        key=f"{prefix}_gene_labels", persist_state="page",
        help=f"Auto labels up to {MAX_SHOWN_GENE_LABELS} genes, skipping names if space is tight. "
             "Show includes every gene, even in larger lists.",
    )
    sample_labels = visibility.cell().selectbox(
        "Sample labels", ("Hide", "Show"), index=int(appearance.sample_labels == "Show"),
        key=f"{prefix}_sample_labels", persist_state="page",
        help="Show adds every sample ID below the heatmap. A 90° rotation works well for long IDs.",
    )
    show_genes = _row_label_style(gene_count, gene_labels) is not None
    show_samples = sample_labels == "Show"
    hint = f"{gene_count:,} genes · {sample_count:,} samples"
    if gene_labels == "Auto" and not show_genes:
        hint += f" · Auto hides gene names above {MAX_SHOWN_GENE_LABELS} genes. Select **Show** to include all."
    if gene_labels == "Show" or show_samples:
        hint += " · If names overlap, reduce the font size, rotate the labels or change the heatmap aspect ratio."
    text.caption(hint)
    fields = text.grid(2, min_column_width=160)

    def size(label, name, *, placeholder=None, disabled=False):
        value = fields.cell().number_input(
            f"{label} (pt)", 4., 20., getattr(appearance, name), .5, format="%.1f",
            key=f"{prefix}_{name}", placeholder=placeholder, required=placeholder is None,
            persist_state="page", disabled=disabled,
            help="Clear for automatic sizing." if placeholder else None,
        )
        return None if disabled else value

    def rotation(label, name, default=0, *, disabled=False):
        angles = ("Auto", *_TEXT_ANGLES) if default == "Auto" else _TEXT_ANGLES
        value = fields.cell().selectbox(
            f"{label} rotation", angles, index=angles.index(default), key=f"{prefix}_{name}",
            format_func=lambda angle: "Auto" if angle == "Auto" else f"{angle}°", persist_state="page",
            disabled=disabled,
            help="Auto turns long gene group labels vertically to free space." if default == "Auto" else None,
        )
        return getattr(appearance, name) if disabled or value == default else value

    return replace(
        appearance, aspect_ratio=aspect, legend_position=legends, scale_position=scale,
        gene_labels=gene_labels, sample_labels=sample_labels,
        gene_font_size=size("Gene names", "gene_font_size", placeholder="Auto", disabled=not show_genes),
        sample_font_size=size("Sample names", "sample_font_size", placeholder="Auto", disabled=not show_samples),
        gene_name_rotation=rotation("Gene name", "gene_name_rotation", disabled=not show_genes),
        sample_name_rotation=rotation("Sample name", "sample_name_rotation", 90, disabled=not show_samples),
        sample_title_size=size(f"{sample_title} labels", "sample_title_size"),
        sample_title_rotation=rotation(sample_title, "sample_title_rotation"),
        gene_title_size=size("Gene cluster labels", "gene_title_size"),
        gene_title_rotation=rotation("Gene cluster", "gene_title_rotation", gene_rotation_default),
        annotation_font_size=size("Annotation names", "annotation_font_size", placeholder=f"Auto ({annotation_default:g})"),
        annotation_rotation=rotation("Annotation name", "annotation_rotation"),
        legend_title_size=size("Legend titles", "legend_title_size"),
        legend_label_size=size("Legend labels", "legend_label_size"),
    )


def _show_appearance_controls(panel, samples, genes, *, has_gene_colors: bool, sample_annotation=None):
    # Small matrices used to set both grid widgets to True on their own.
    # A live session may carry those values. Only explicit overrides survive.
    if "_heatmap_grids_initialized" not in st.session_state:
        for key in ("heatmap_cell_outline", "heatmap_annotation_cell_outline"):
            # Push an explicit value to an open browser. Merely deleting the
            # server-side key lets a previously checked control restore itself.
            st.session_state[key] = st.session_state.pop(f"_{key}_override", False)
        st.session_state["_heatmap_grids_initialized"] = True
    current = DEFAULT_HEATMAP_APPEARANCE
    labels, border = panel.columns(2)
    sample_title = "Sample group" if sample_annotation else "Sample cluster"
    sample_gap = labels.slider(
        f"{sample_title} gap (mm)", 0.0, 3.0, current.split_gap_mm, step=0.25,
        key="heatmap_split_gap", persist_state="page", help="Spacing between sample groups.",
    )
    gene_gap = labels.slider(
        "Gene cluster gap (mm)", 0.0, 3.0,
        current.split_gap_mm if current.gene_split_gap_mm is None else current.gene_split_gap_mm,
        step=0.25, key="heatmap_gene_split_gap", persist_state="page",
    )
    annotation_height = labels.slider(
        "Sample annotation height (mm)", 2.0, 12.0, current.annotation_height_mm or 8.0,
        step=0.5, key="heatmap_annotation_height", persist_state="page",
    )
    legends = border.toggle(
        "Annotation legends", value=current.annotation_legends,
        key="heatmap_annotation_legends", persist_state="page",
    )
    scale = border.toggle("Expression scale legend", value=current.expression_legend, key="heatmap_expression_legend", persist_state="page")
    color_cluster_labels = border.toggle(
        "Color group labels" if sample_annotation else "Color cluster labels",
        value=current.color_cluster_labels, key="heatmap_color_cluster_labels", persist_state="page",
        help="Use the shared colors for the gene and sample group titles.",
    )
    sample_track = border.toggle(
        f"{sample_title} track", value=current.sample_cluster_track, key="heatmap_sample_cluster_track", persist_state="page",
    )
    gene_track = border.toggle(
        "Gene cluster track", value=current.gene_cluster_track, key="heatmap_gene_cluster_track", persist_state="page",
        disabled=not has_gene_colors, help="Available when the selected genes are grouped.",
    )
    appearance = HeatmapAppearance(
        sample_group_label=sample_annotation,
        annotation_legends=legends, split_gap_mm=sample_gap,
        gene_split_gap_mm=None if gene_gap == sample_gap else gene_gap,
        sample_cluster_track=sample_track, gene_cluster_track=gene_track, expression_legend=scale,
        annotation_height_mm=None if annotation_height == 8.0 else annotation_height,
        color_cluster_labels=color_cluster_labels,
    )
    appearance = heatmap_layout_controls(panel, appearance, prefix="heatmap", gene_count=genes, sample_count=samples)
    return heatmap_border_controls(panel, appearance, prefix="heatmap")


def heatmap_border_controls(panel, appearance: HeatmapAppearance, *, prefix: str) -> HeatmapAppearance:
    """Share opt-in cell grids without affecting the outer track or matrix borders."""
    borders = panel.expander("Borders").grid(2, min_column_width=250)
    values = {}
    for field, label in (
        ("outline", "Heatmap outline"), ("annotation_outline", "Annotation track outline"),
        ("cell_outline", "Heatmap cell grid"), ("annotation_cell_outline", "Annotation cell grid"),
    ):
        box = borders.cell()
        key = f"{prefix}_{field}"
        values[field] = box.toggle(label, value=getattr(appearance, field), key=key, persist_state="page")
        color_panel, width_panel = box.columns(2)
        values[f"{field}_color"] = color_panel.color_picker(
            "Color", value=getattr(appearance, f"{field}_color"),
            key=f"{key}_color", disabled=not values[field], persist_state="page",
        ).upper()
        values[f"{field}_width"] = width_panel.number_input(
            "Width (pt)", value=getattr(appearance, f"{field}_width"), min_value=0.25, max_value=5.0, step=0.25,
            key=f"{key}_width", disabled=not values[field], persist_state="page",
        )
    return replace(appearance, **values)


def _show_annotations(panel, annotations, cohort, cancer_type, palette, *, edit_cluster_colors, reset=None,
                      sample_annotation=None):
    default_tracks = (
        DEFAULT_TCGA_TRACKS.get(cancer_type, ("Gender",))
        if cohort == "TCGA"
        else DEFAULT_COHORT_TRACKS.get(cohort, ())
    )
    options = [
        column for column in annotations
        if column != "Cluster" and column != sample_annotation
        and any(
            value.strip() and not value.lower().startswith(_MISSING_PREFIXES)
            for value in annotations[column].unique()
        )
    ]
    key = f"heatmap_tracks:{cohort}:{cancer_type or ''}"
    if sample_annotation:
        # The split already supplies this track. Leave the user's clustering view intact.
        default_tracks = st.session_state.get(key, default_tracks)
        key += f":split:{sample_annotation}"
    previous = st.session_state.get(key)
    default = [track for track in default_tracks if track in options]
    if reset is not None:
        reset[key] = default
    if previous is not None:
        available = [track for track in previous if track in options]
        if available != previous:
            st.session_state[key] = available
        default = None

    if panel is None:
        chosen = default if previous is None else available
    else:
        panel.subheader(":blue[Annotations]")
        chosen = panel.multiselect("Heatmap annotations", options, default=default, key=key, persist_state="page")
    tracks = annotations[["Cluster", *chosen]].replace("", "nan")
    rows = []
    for column in tracks.columns:
        values = sorted(tracks[column].unique())
        if column == "Cluster" and not edit_cluster_colors:
            rows.extend((column, value, palette[value].upper()) for value in values)
            continue
        known_colors = palette if column == "Cluster" else CATEGORY_COLORS.get(column)
        with panel.expander(column) if panel is not None else nullcontext():
            for index, value in enumerate(values):
                if known_colors is not None:
                    color = known_colors.get(value, _UNKNOWN_COLOR)
                elif value.lower().startswith(_UNCOLORED_PREFIXES):
                    color = _UNKNOWN_COLOR
                else:
                    color = DEFAULT_CATEGORY_COLORS[index % len(DEFAULT_CATEGORY_COLORS)]
                picker = f"heatmap_annotation_color:{column!r}:{value!r}"
                if reset is not None and column != "Cluster":
                    reset[picker] = color
                color = (st.session_state.get(picker, color) if panel is None else
                         st.color_picker(value, value=color, key=picker, persist_state="page"))
                rows.append((column, value, color.upper()))
    return tracks, pd.DataFrame(rows, columns=["column", "type", "color"])


def _table_revision(table: pd.DataFrame) -> tuple:
    digest = sha256(pd.util.hash_pandas_object(table, index=True).to_numpy().tobytes()).digest()
    return tuple(table.columns), tuple(table.dtypes), digest


def _valid_plot(path: Path) -> bool:
    return path.is_file() and path.stat().st_size > 0


def _remove_outputs(outputs: tuple[Path, ...]) -> None:
    for path in outputs:
        path.unlink(missing_ok=True)


def _export_tracks(tracks, colors, survival):
    groups = set() if survival.empty else set(survival["Cluster"].dropna().astype(str))
    clusters = colors.loc[colors["column"].eq("Cluster") & colors["type"].isin(groups),
                          ["type", "color"]].rename(columns={"type": "cluster"})
    return {"annotations": tracks, "annotation_colors": colors, "cluster_colors": clusters}


def show_expression_heatmap(
    *,
    matrix: pd.DataFrame,
    samples: pd.Series,
    genes: pd.Series,
    annotations: pd.DataFrame,
    survival: pd.DataFrame,
    user_id: str,
    cohort: str,
    cancer_type: str | None,
    output_files: tuple[str, str, str, str],
    matrix_revision: tuple,
    sample_palette: Mapping[str, str] | None = None,
    gene_palette: Mapping[str, str] | None = None,
    sample_annotation: str | None = None,
    toolbar=st,
    active: bool = True,
) -> tuple[dict[str, pd.DataFrame], Callable[[], bytes] | None, Callable[[], bytes] | None]:
    """Render the PNG previews and return annotation tables and PDF callables."""
    outputs = tuple(map(Path, output_files))
    heatmaps, survival_plots = outputs[:2], outputs[2:]
    png_path = heatmaps[0]
    survival_png = survival_plots[0]
    state_key = "_clustering_heatmap_render"
    survival_state = _SURVIVAL_STATE
    try:
        samples = samples.astype("string")
        genes = genes.astype("string")
        if not (2 <= samples.nunique() < 20 and 1 <= genes.nunique() < 20):
            _remove_outputs(outputs)
            st.session_state.pop(state_key, None)
            st.session_state.pop(survival_state, None)
            if active:
                st.info("The heatmap requires 2–19 sample groups and 1–19 gene groups." if sample_annotation
                        else "The heatmap requires 2–19 sample clusters and 1–19 gene groups.")
            return {}, None, None

        annotations = annotations.reindex(samples.index).astype("string").fillna("")
        annotations = annotations.assign(Cluster=samples)
        default_sample_colors = default_cluster_palette(samples)
        sample_colors = (
            default_sample_colors if sample_palette is None else
            {label: sample_palette.get(label, color) for label, color in default_sample_colors.items()}
        )
        order_revision = (user_id, matrix_revision, tuple(samples.items()), tuple(genes.items()))
        if not active:
            # Keep annotation exports in sync even when a sidebar edit changes labels.
            previous = st.session_state.get(state_key, (None, None))[0]
            if previous and previous[0][0] != order_revision:
                st.session_state.pop(state_key, None)
            tracks, colors = _show_annotations(
                None, annotations, cohort, cancer_type, sample_colors, edit_cluster_colors=sample_palette is None,
                sample_annotation=sample_annotation,
            )
            return _export_tracks(tracks, colors, survival), None, None
        # PanCancer uses the Z-score toggle for the title, avoiding a separate
        # full-matrix percentile scan just for the controls.
        pancancer = cohort == "TCGA" and st.session_state.get("tcga_tumor_type") == "PanCancer"
        percentiles = None if pancancer else _expression_percentiles(matrix_revision, matrix)

        panel = toolbar.popover(
            "Advanced heatmap settings", icon=":material/tune:", key="cluster_heatmap_settings",
        )
        _show_expression_palette(panel)
        settings, dendrograms = _show_expression_controls(panel, percentiles, len(samples), len(genes))
        gene_colors = {
            label: gene_palette[label].upper()
            for label in sorted(genes.unique()) if gene_palette and label in gene_palette
        }
        appearance = _show_appearance_controls(
            panel, len(samples), len(genes), has_gene_colors=len(gene_colors) > 1, sample_annotation=sample_annotation,
        )
        if sample_palette is not None:
            render_cluster_color_editor(
                panel.expander("Sample group colors" if sample_annotation else "Sample cluster colors"),
                sample_colors, axis="sample", editor="heatmap", live=True,
            )
        if gene_colors:
            render_cluster_color_editor(
                panel.expander("Gene cluster colors"), gene_colors, axis="gene", editor="heatmap", live=True,
            )
        reset = {}
        tracks, colors = _show_annotations(
            panel, annotations, cohort, cancer_type, sample_colors, edit_cluster_colors=sample_palette is None,
            reset=reset, sample_annotation=sample_annotation,
        )
        panel.button("Reset to defaults", icon=":material/restart_alt:", type="tertiary",
                     key="cluster_heatmap_reset", on_click=_reset_expression_heatmap, args=(len(samples), len(genes), reset),
                     help="Reset the heatmap layout, expression scale and annotation colors. Keep group colors.")
        palettes = {
            str(field): dict(zip(group["type"], group["color"], strict=True))
            for field, group in colors.groupby("column", sort=False)
        }
        source = ExpressionInputs(matrix, genes, samples, tracks, palettes, gene_colors)

        tables = _export_tracks(tracks, colors, survival)
        survival_clusters = tables["cluster_colors"]
        # Older two-group previews used a logrank label for the Cox Wald test.
        survival_revision = (
            "km-style-v4", user_id, sample_annotation, _table_revision(survival), _table_revision(survival_clusters)
        ) if len(survival_clusters) > 1 else None
        cached_survival = st.session_state.get(survival_state)
        reuse_survival = (
            survival_revision is not None and cached_survival is not None
            and len(cached_survival) == 2 and cached_survival[0] == survival_revision
            and (cached_survival[1] is None or _valid_plot(survival_png))
        )
        survival_preview = cached_survival[1] if reuse_survival else None
        previous_survival = None
        if (
            sample_palette is not None and not reuse_survival and survival_revision is not None
            and cached_survival is not None and len(cached_survival) == 2
            and cached_survival[0][:-1] == survival_revision[:-1]
            and isinstance(cached_survival[1], ClusterSurvivalPlot)
        ):
            previous_survival = cached_survival[1]
        if not reuse_survival:
            _remove_outputs(survival_plots)
            st.session_state.pop(survival_state, None)
        layout_revision = order_revision, _table_revision(tracks), settings, dendrograms, appearance
        palette_revision = _table_revision(colors), tuple(gene_colors.items())
        revision = layout_revision, palette_revision
        prior_revision, preview = st.session_state.get(state_key, (None, None))
        # A previous eager preview has no PDF render snapshot.
        if not preview or preview is True or not _valid_plot(png_path) or not prior_revision or len(prior_revision) != 2:
            prior_layout, prior_palette = None, None
        else:
            prior_layout, prior_palette = prior_revision
        refresh_colors = layout_revision == prior_layout and palette_revision != prior_palette
        reuse_style = preview if refresh_colors else None
        if revision != prior_revision or preview is True or (preview and prior_layout is None):
            _remove_outputs(heatmaps)
            preview = None
            st.session_state[state_key] = revision, preview
        draw_heatmap = preview is None
        draw_survival = survival_revision is not None and not reuse_survival and preview is not False
        if draw_heatmap or draw_survival:
            from .session_artifacts import ensure_directory

            ensure_directory(png_path.parent)
            spinner = (
                "Drawing heatmap and survival plot…" if draw_heatmap and draw_survival
                else "Drawing heatmap…" if draw_heatmap else "Drawing survival plot…"
            )
            with st.spinner(spinner, show_time=True):
                if draw_heatmap:
                    preview = _draw_expression(
                        source, settings, dendrograms, png_path, appearance, order_revision,
                        reuse_style=reuse_style,
                    ) or False
                    if not preview:
                        _remove_outputs(heatmaps)
                    st.session_state[state_key] = revision, preview
                if preview and draw_survival:
                    try:
                        survival_colors = dict(zip(survival_clusters["cluster"], survival_clusters["color"], strict=True))
                        if previous_survival and set(previous_survival.groups) == survival_colors.keys():
                            survival_preview = replace(
                                previous_survival, colors=tuple(survival_colors[group] for group in previous_survival.groups),
                            )
                        else:
                            survival_preview = prepare_cluster_survival_plot(normalize_survival_rows(survival), survival_colors)
                            if sample_annotation:
                                survival_preview = replace(survival_preview, sample_group_label=sample_annotation)
                        render_cluster_survival_preview(survival_preview, survival_png)
                    except Exception:
                        log.exception("The cluster survival plot failed.")
                        survival_preview = None
                    if not _valid_plot(survival_png):
                        survival_preview = None
                        _remove_outputs(survival_plots)
                    st.session_state[survival_state] = survival_revision, survival_preview
        if preview is False:
            st.error("The expression heatmap could not be generated with these settings.")
        # The state retains only the style. Bind the read-only matrix of this
        # rerun so an older prepared matrix is released when its cache expires.
        heatmap_pdf = partial(render_expression_pdf, source, preview) if preview else None
        survival_pdf = partial(cluster_survival_pdf, survival_preview) if preview and survival_preview else None
        return tables, heatmap_pdf, survival_pdf
    except (OSError, KeyError, ValueError) as error:
        _remove_outputs(outputs)
        st.session_state.pop(state_key, None)
        st.session_state.pop(survival_state, None)
        log.exception("The clustering plot settings could not be applied.")
        st.error(f"The clustering plot settings could not be applied. {error}")
        return {}, None, None


@cache_analysis_data(max_entries=1)
def _styled_survival_png(plot: ClusterSurvivalPlot) -> bytes:
    return cluster_survival_png(plot)


@st.fragment
def show_cluster_survival(png_path, pdf_path, default_pdf, *, sample_palette=None):
    """Keep the original disk preview for reset and restyle only the fitted curves."""
    _, plot = st.session_state[_SURVIVAL_STATE]
    preview = st.container()
    with st.container(horizontal=True, vertical_alignment="center"):
        styled = survival_plot_settings(plot, scope="cluster")
        if sample_palette:
            cluster_color_menu("sample", sample_palette, editor="survival")
        if styled is plot:
            image = png_path
            downloads = {"Download PDF": default_pdf}
        else:
            image = _styled_survival_png(styled)
            downloads = {"Download PNG": lambda: image, "Download PDF": partial(cluster_survival_pdf, styled)}
        render_plot_downloads(
            {"Download PNG": png_path, "Download PDF": pdf_path},
            key="cluster-survival", render_on_download=downloads,
        )
    preview.image(display_preview(image), width="stretch")


def _draw_expression(
    source: ExpressionInputs, settings, dendrograms, png_path, appearance, order_revision,
    *, reuse_style=None,
) -> ExpressionHeatmapStyle | None:
    high, mid, low, top, upper, center, lower, bottom, name = settings
    show_column_dendrogram, show_row_dendrogram = dendrograms
    try:
        inputs = prepare_expression_inputs(
            source.matrix, source.row_split, source.column_split, source.annotations, source.annotation_colors,
            gene_colors=source.gene_colors,
        )
        if reuse_style is not None:
            reuse_style.render(inputs, png_path=png_path)
            style = reuse_style
        else:
            style = render_expression_heatmap(
                inputs,
                percentiles=(low, mid, high),
                colors=(bottom, lower, center, upper, top),
                name=name,
                show_row_dendrogram=show_row_dendrogram,
                show_column_dendrogram=show_column_dendrogram,
                png_path=png_path,
                appearance=appearance,
                order_revision=order_revision,
            )
    except Exception:
        log.exception("The expression heatmap renderer failed.")
        return None
    return style if _valid_plot(png_path) else None
