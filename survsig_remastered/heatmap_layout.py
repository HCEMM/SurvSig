"""Measure the expression heatmap's labels and legends before drawing either export."""

from copy import copy
from math import ceil, isfinite


def device_size(default, ratio):
    """Preserve the original physical scale along the shorter dimension."""
    if ratio is None:
        return default
    if not isfinite(ratio) or not 0.5 <= ratio <= 2.5:
        raise ValueError("Choose a heatmap width to height ratio between 0.5 and 2.5.")
    base = min(default)
    return (round(base * ratio), base) if ratio >= 1 else (base, round(base / ratio))


def cluster_titles(labels, style, *, sample=False):
    """Use measured boxes so TileSig staggers adjacent labels instead of truncating them."""
    from tilesig import textbox_grob

    colors = style.get("col", ["black"] * len(labels))
    return [
        textbox_grob(
            str(label), gp={**style, "col": color}, background_gp={"fill": None, "col": None},
            padding=[3 if sample else 0.5, 0.5],
        )
        for label, color in zip(labels, colors, strict=True)
    ]


def _measure(packed):
    return packed.measure(dpi=72, font_family="Arial", padding_mm=0)


def pack_legends(scale, annotations, width_mm, height_mm, style):
    """Lay out the scale and the complete annotation block as two movable groups."""
    from tilesig import PackedLegends

    position = style.legend_position
    stacked = style.scale_position in ("Above", "Below")
    scale_group = PackedLegends(scale) if style.expression_legend else None
    scale_w, scale_h = _measure(scale_group) if scale_group else (0, 0)
    annotation_group = None
    if position in ("Auto", "Right", "Left"):
        if annotations:
            available = height_mm - 6 - (scale_h + 3 if stacked else 0)
            annotation_group = PackedLegends(*annotations, max_height=max(1, available), gap_mm=3)
            try:
                width, _ = _measure(annotation_group)
            except ValueError:
                # A single legend can be taller than the original device.
                annotation_group = PackedLegends(*annotations, gap_mm=3)
                width = width_mm
            if position == "Auto" and width > width_mm * .31:
                position = "Bottom"
        if position == "Auto":
            position = "Right"

    if position in ("Top", "Bottom"):
        if scale_group:
            scale = copy(scale)
            scale.direction = "horizontal"
            scale_group = PackedLegends(scale)
            scale_w, _ = _measure(scale_group)
        if annotations:
            available = width_mm - 6 - (scale_w + 3 if not stacked else 0)
            compact = []
            widest = 0
            for item in annotations:
                item_width = _measure(PackedLegends(item))[0]
                if item_width > available:
                    item = copy(item)
                    item.ncol = 1
                    item_width = _measure(PackedLegends(item))[0]
                compact.append(item)
                widest = max(widest, item_width)
            # Allow for differences in font metrics between native sinks.
            available = max(available, 1.05 * widest)
            annotation_group = PackedLegends(*compact, direction="horizontal", max_width=available, gap_mm=2)
    groups = [scale_group, annotation_group]
    if style.scale_position in ("Below", "Right"):
        groups.reverse()
    return [group for group in groups if group is not None], position


def _legend_block(legends, units, stacked, gap):
    scenes = []
    width = height = 0
    for packed in legends:
        item = packed._layout(units, padding_mm=0)
        x = 0 if stacked or not scenes else width + gap
        y = height + gap if stacked and scenes else 0
        w, h = item["width"], item["height"]
        scenes.append({"packed": packed, "layout": item, "box": (x, y, w, h)})
        width, height = max(width, x + w), max(height, y + h)
    return scenes, width, height


def _track_name_boxes(plot, layout):
    """Align the ink, not the end anchor, of a rotated name with its band."""
    from tilesig.annotation_layout import ordered
    from tilesig.annotation_names import name_geometry
    from tilesig.name_layout import envelope

    x = layout["heatmap_x"]
    cursor = layout["heatmap_y"] - plot._appearance.mm(1)
    for track, gap in ordered(plot, plot.top_annotations, backwards=True):
        height = plot._annot_height(track)
        cursor -= height
        # Each top annotation in the expression heatmap is a single color band.
        label = str(track.df.columns[0])
        geometry = name_geometry(track, plot, x, x + layout["heatmap_w"], cursor, height, False, label)
        if geometry:
            tx, ty, text, size, anchor, bold, angle, _, _ = geometry
            node = {"x": tx, "y": ty, "text": text, "rotation": angle, "size": size,
                    "bold": bold, "anchor": anchor}
            left, top, right, bottom = envelope(node, plot._appearance.font_family)
            dx = min(0., tx - right) if angle else 0
            dy = ty - (top + bottom) / 2 if angle else 0
            plot._annotation_name_shifts[id(track), label] = dx, dy
            yield left + dx, top + dy, right + dx, bottom + dy
        cursor -= gap


def _align_gene_titles(plot, layout):
    """Align labels to the tree while keeping separate lanes for overlapping slices."""
    from tilesig.name_layout import envelope, union

    units = plot._appearance
    gap = units.mm(1)
    x, y = layout["heatmap_x"], layout["heatmap_y"]
    w, h = layout["heatmap_w"], layout["heatmap_h"]
    edge = x - layout["left_extent"]
    boxes = [(edge, y - layout["top_extent"], x + w + layout["right_extent"], y + h + layout["bottom_extent"])]
    placed = list(_track_name_boxes(plot, layout))
    boxes.extend(placed)
    for node in layout["title_nodes"]:
        if node["component"] == "row_title":
            _, top, right, bottom = envelope(node, units.font_family)
            limit = min([edge] + [bx for bx, by, _, end in placed if top < end and by < bottom])
            node["x"] += limit - gap - right
            placed.append(envelope(node, units.font_family))
    for key in ("title_nodes", "row_name_nodes", "column_name_nodes", "cluster_label_nodes"):
        boxes.extend(envelope(node, units.font_family) for node in layout[key])
    left, top, right, bottom = union(boxes)
    layout["heatmap_component_box"] = left, top, right - left, bottom - top


def _move_content(layout, dx, dy):
    layout["heatmap_x"] += dx
    layout["heatmap_y"] += dy
    for key in ("title_nodes", "row_name_nodes", "column_name_nodes", "cluster_label_nodes"):
        for node in layout[key]:
            node["x"] += dx
            node["y"] += dy
    for key in (
        "heatmap_component_box", "row_names_box", "column_names_box", "row_dend_box",
        "column_dend_box", "row_dend_component_box", "column_dend_component_box",
    ):
        if layout.get(key):
            x, y, w, h = layout[key]
            layout[key] = x + dx, y + dy, w, h


def fit_device(plot, legends, size):
    """Fixed square correlation device with its original side-by-side legend layout."""
    from tilesig.appearance import compute_layout

    width, height = (size, size) if isinstance(size, int) else size
    units = plot._appearance
    margin = units.mm(2)
    gap = units.mm(1)
    scenes, legend_w, legend_h = _legend_block(legends, units, False, gap)
    for _ in range(2):
        layout = compute_layout(plot)
        x, _, w, _ = layout["heatmap_component_box"]
        body_w = width - (x + w - layout["heatmap_w"]) - legend_w - (gap if scenes else 0) - margin
        body_h = height - layout["heatmap_y"] - margin
        if min(body_w, body_h) <= 0:
            raise ValueError("The heatmap annotations and labels exceed the fixed export device.")
        plot._shared_body = (body_w, body_h)
    layout = compute_layout(plot)
    x, _, w, _ = layout["heatmap_component_box"]
    center = layout["heatmap_y"] + layout["heatmap_h"] / 2
    top = max(margin, min(center - legend_h / 2, height - margin - legend_h))
    for scene in scenes:
        sx, sy, sw, sh = scene["box"]
        scene["box"] = x + w + gap + sx, top + sy, sw, sh
    layout.update(full_w=width, full_h=height, legend_scenes=scenes)
    return layout


def _fit_names(plot, width, height, desired_width, desired_height, ratio):
    """Make room for explicitly requested names within the native device budget."""
    w, h = max(width, desired_width), max(height, desired_height)
    if ratio:
        w, h = max(w, h * ratio), max(h, w / ratio)
    if w <= width and h <= height:
        return width, height
    # Leave room for TileSig's intermediate legend/title measurements. Never
    # drop a manually shown ID or shrink the original figure to fit names.
    edge = .98 * min(plot.max_canvas_dimension, 12_000)
    budget = .95 * min(plot.max_canvas_pixels, 30_000_000)
    w, h = min(w, edge), min(h, edge)
    if ratio:
        w, h = min(w, h * ratio), min(h, w / ratio)
    scale = min(1., (budget / (w * h)) ** .5)
    return (
        max(width, round(min(w * scale, budget / height))),
        max(height, round(min(h * scale, budget / width))),
    )


def fit_expression(plot, legends, size, *, position, style, name_pitch=(0., 0.)):
    """Fit the matrix inside the requested page with room for labels on all four sides."""
    from tilesig.appearance import compute_layout

    width, height = size
    units = plot._appearance
    margin = units.mm(2)
    stacked = style.scale_position in ("Above", "Below")
    side = position in ("Left", "Right")
    scenes, legend_w, legend_h = _legend_block(legends, units, stacked, units.mm(3))
    gap = units.mm(2) if scenes else 0
    side_space = legend_w + gap if side else 0
    end_space = 0 if side else legend_h + gap
    # Reserve space for the actual glyphs. A narrow slice can move a title onto
    # another line as the available width changes on the second layout pass.
    for attempt in range(4):
        layout = compute_layout(plot)
        _align_gene_titles(plot, layout)
        x, y, w, h = layout["heatmap_component_box"]
        extra_w = w - layout["heatmap_w"] + 2 * margin + side_space
        extra_h = h - layout["heatmap_h"] + 2 * margin + end_space
        width = max(width, ceil(legend_w + 2 * margin), ceil(extra_w + size[0] * .20))
        height = max(height, ceil(legend_h + 2 * margin), ceil(extra_h / .68))
        if style.aspect_ratio:
            width = max(width, round(height * style.aspect_ratio))
            height = max(height, round(width / style.aspect_ratio))
        if any(name_pitch):
            # Derive the new body size from cell pitch so the original split gaps
            # and space occupied by titles, annotations and legends stay intact.
            required_w = layout["heatmap_w"] + (units.pt(name_pitch[0]) - layout["cell_w"]) * layout["n_cols"]
            required_h = layout["heatmap_h"] + (units.pt(name_pitch[1]) - layout["cell_h"]) * layout["n_rows"]
            width, height = _fit_names(plot, width, height, required_w + extra_w, required_h + extra_h,
                                       style.aspect_ratio)
        body_w, body_h = width - extra_w, height - extra_h
        if min(body_w, body_h) <= 0:
            raise ValueError("The heatmap annotations and labels exceed the export device.")
        if abs(layout["heatmap_w"] - body_w) < .01 and abs(layout["heatmap_h"] - body_h) < .01:
            break
        if attempt < 3:
            plot._shared_body = (body_w, body_h)

    width = max(width, ceil(w + side_space + 2 * margin - 1e-6))
    height = max(height, ceil(h + end_space + 2 * margin - 1e-6))
    if style.aspect_ratio:
        width = max(width, round(height * style.aspect_ratio))
        height = max(height, round(width / style.aspect_ratio))
    if width * height > 30_000_000 or max(width, height) > 12000:
        raise ValueError("These labels need a larger page. Reduce the font sizes or select fewer annotations.")
    _move_content(layout, margin - x + (side_space if position == "Left" else 0),
                  margin - y + (end_space if position == "Top" else 0))
    if side:
        legend_x = margin if position == "Left" else width - margin - legend_w
        center = layout["heatmap_y"] + layout["heatmap_h"] / 2
        legend_y = max(margin, min(center - legend_h / 2, height - margin - legend_h))
    else:
        legend_x = (width - legend_w) / 2
        legend_y = margin if position == "Top" else height - margin - legend_h
    for scene in scenes:
        sx, sy, sw, sh = scene["box"]
        scene["box"] = legend_x + sx, legend_y + sy, sw, sh
    layout.update(full_w=width, full_h=height, legend_scenes=scenes, legend_x=legend_x)
    return layout
