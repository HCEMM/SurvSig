"""Download plot exports beside the plot, reading files only on request."""

from collections.abc import Callable
from functools import wraps
from hashlib import sha256
from io import BytesIO
from mimetypes import guess_type
from pathlib import Path
from time import monotonic
from types import SimpleNamespace

import streamlit as st
from PIL import Image

from .cache_policy import ML_CACHE_TTL_SECONDS


def display_preview(source: bytes | str | Path) -> bytes:
    """Cache only the display copy. Match Streamlit's stretched PNG/RGB preview at 1460px."""
    data = source if isinstance(source, bytes) else Path(source).read_bytes()
    key = sha256(data).digest()
    cache = st.session_state.setdefault("_raster_previews", {})
    now = monotonic()
    for old, (created, _) in list(cache.items()):
        if now - created >= ML_CACHE_TTL_SECONDS:
            del cache[old]
    if key in cache:
        cache[key] = cache.pop(key)
        return cache[key][1]
    with Image.open(BytesIO(data)) as original:
        if original.mode not in ("RGBA", "RGB") or original.format != "PNG":
            return data
        image = original
        if original.width > 1460:
            size = (1460, max(1, original.height * 1460 // original.width))
            image = original.resize(size, Image.Resampling.BILINEAR)
        elif original.mode == "RGBA":
            return data
        buffer = BytesIO()
        image.save(buffer, "PNG" if image.mode == "RGBA" else "JPEG", quality=90)
        preview = buffer.getvalue()
    if len(preview) <= 2 * 1024**2:
        if len(cache) >= 4:
            del cache[next(iter(cache))]
        cache[key] = now, preview
    return preview


def plot_settings(key: str):
    """Keep the per-plot controls consistent across analysis tabs."""
    return st.popover("Plot advanced settings", icon=":material/tune:", key=key)


def bind_plotly_preview(builder, constructor: str):
    """Use a legacy Plotly builder without its eager image export."""
    from plotly import express

    from .expression_heatmap import _bind

    create_figure = getattr(express, constructor)

    @wraps(builder)
    def render(*args, **kwargs):
        figures = []

        def create(*plot_args, **plot_kwargs):
            figure = create_figure(*plot_args, **plot_kwargs)
            figure.write_image = lambda *_args, **_kwargs: None
            figures.append(figure)
            return figure

        # Only the figures built by this invocation shadow write_image.
        local_express = SimpleNamespace(colors=express.colors, **{constructor: create})
        try:
            return _bind(builder, px=local_express)(*args, **kwargs)
        finally:
            for figure in figures:
                del figure.write_image

    return render


def plotly_preview_options(figure, options: dict) -> dict:
    """Store the Clustering chart defaults in the figure used for PDF export."""
    if options.get("theme", "streamlit") == "streamlit":
        # The Streamlit browser theme doesn't reach the server-side renderer.
        # Set the relevant light-theme defaults on the shared figure instead.
        figure.update_layout(
            paper_bgcolor=st.get_option("theme.backgroundColor") or "#FFFFFF",
            font_color="rgba(0,0,0,0.7)", font_size=12,
            margin=dict(l=0, r=0, pad=8),
        )
        if figure.layout.title.text:
            figure.update_layout(title=dict(
                text=f"<b>{figure.layout.title.text}</b>", x=0, xanchor="left",
                pad=dict(l=4), font=dict(size=16, color=st.get_option("theme.textColor") or "#000000"),
            ))
        if figure.layout.xaxis.title.text is not None:
            figure.update_xaxes(showgrid=False, zeroline=False, automargin=True, tickfont_size=12, title_font_size=14)
            figure.update_yaxes(automargin=True, tickfont_size=12, title_font_size=14, zerolinecolor="rgba(0,0,0,0.1)")
    figure.update_traces(hoverinfo="skip", hovertemplate=None)
    figure.update_xaxes(showspikes=False)
    figure.update_yaxes(showspikes=False)
    figure.update_scenes(hovermode=False, xaxis_showspikes=False, yaxis_showspikes=False, zaxis_showspikes=False)
    is_scatter_3d = any(trace.type == "scatter3d" for trace in figure.data)
    if is_scatter_3d:
        # Match the original upright camera's default rotation and mouse bindings.
        figure.update_scenes(dragmode="turntable", selector=lambda scene: scene.dragmode is None)
    # Plotly uses the same fixed light-blue fill for hovered and active menu buttons.
    for menu in figure.layout.updatemenus:
        menu.bgcolor = "#F4FAFF"
    figure.update_layout(width=figure.layout.width or 700, height=figure.layout.height or 450, hovermode=False)
    config = {
        **(options.get("config") or {}), "displayModeBar": True, "showTips": False,
        "scrollZoom": "gl3d" if is_scatter_3d else False,
    }
    return {**options, "width": "content", "theme": None, "config": config}


def render_plot_downloads(
    plots: dict[str, str | Path], *, key: str,
    render_on_download: dict[str, Callable[[], bytes]] | None = None,
) -> None:
    available = []
    render_on_download = render_on_download or {}
    for label, filename in plots.items():
        path = Path(filename)
        if label in render_on_download:
            available.append((label, path, render_on_download[label]))
        elif path.is_file():
            available.append((label, path, path.resolve().read_bytes))
    if not available:
        return
    grouped = len(available) > 1
    panel = st.popover("Download", icon=":material/download:", key=f"plot_formats:{key}") if grouped else st
    for position, (label, path, data) in enumerate(available):
        panel.download_button(
            label.removeprefix("Download ") if grouped else label,
            data=data, file_name=path.name, type="tertiary" if grouped else "secondary",
            width="stretch" if grouped else "content",
            mime=guess_type(path.name)[0] or "application/octet-stream",
            on_click="ignore", key=f"plot_download:{key}:{position}",
        )
