"""Interactive Clustering scatter previews with compact Plotly camera playback."""

from functools import lru_cache
from math import cos, sin, tau

import pandas as pd

from .large_data import use_webgl

_STEPS = 300
_TURNS = 10


@lru_cache(maxsize=1)
def _camera_orbit():
    """Only the viewpoint moves. Reuse its input-independent coordinates across plots."""
    return tuple(
        (str(step), 2.5 * cos(tau * step / _STEPS), 2.5 * sin(tau * step / _STEPS))
        for step in range(_STEPS)
    )


def _points(embedding, labels, names):
    import plotly.express as px

    points = pd.DataFrame({
        **{axis: embedding[:, i] for i, axis in enumerate("xyz"[:embedding.shape[1]])},
        "Clusters": labels, "Samples": names,
    }).sort_values("Clusters")
    points["Clusters"] = points["Clusters"].astype(str)
    colors = px.colors.qualitative.Set1 if points["Clusters"].nunique() <= 9 else px.colors.qualitative.Light24
    return points, colors


def scatter_2d(embedding, labels, names, subject):
    """Keep 2D navigation interactive without a DOM node for every large-series point."""
    import plotly.express as px

    points, colors = _points(embedding, labels, names)
    figure = px.scatter(points, x="x", y="y", color="Clusters", hover_name="Samples",
                        render_mode="webgl" if use_webgl(len(points)) else "svg",
                        color_discrete_sequence=colors, width=550, height=550)
    size = 10 if len(points) > 500 else 12.5 if 150 < len(points) < 500 else 15
    figure.update_traces(marker_size=size, marker_line_width=2, marker_line_color="black", marker_opacity=.85)
    font = dict(color="black", family="Arial")
    axis = dict(showline=True, linewidth=2, linecolor="black", tickcolor="black", title_standoff=True,
                gridcolor="black", tickfont=font, title_font=font, autorange=True)
    figure.update_xaxes(**axis)
    figure.update_yaxes(**axis)
    figure.update_layout(
        title="Clustering Result of Gene" if subject == "gene" else "Clustering Result of Samples",
        plot_bgcolor="#FFFFFF", scattergap=1., autosize=False, font_family="Arial",
        legend=dict(x=-.1, y=1, xanchor="right", yanchor="top", font=dict(size=16, **font),
                    title_font=dict(size=20, **font), bgcolor="rgba(255,255,255,0.8)",
                    bordercolor="black", borderwidth=1),
    )
    return figure


def scatter_3d(embedding, labels, names):
    """Preserve the original traces, sizes and timing with one named cycle of frames."""
    import plotly.express as px

    points, colors = _points(embedding, labels, names)
    figure = px.scatter_3d(
        points, x="x", y="y", z="z", color="Clusters", hover_name="Samples",
        color_discrete_sequence=colors, width=1000, height=650,
    )
    size = 9 if len(points) > 500 else 10 if 150 < len(points) < 500 else 12.5
    figure.update_traces(marker_size=size, marker_line_width=2, marker_line_color="black", marker_opacity=1)

    orbit = _camera_orbit()
    figure.frames = [
        dict(name=name, layout=dict(scene_camera=dict(
            up=dict(x=0, y=0, z=1), center=dict(x=0, y=0, z=0), eye=dict(x=x, y=y, z=.5),
        )))
        for name, x, y in orbit
    ]
    sequence = [name for name, _, _ in orbit] * _TURNS
    figure.update_layout(
        # Leave the lower axis titles inside the WebGL viewport on narrow panels.
        scene_camera_eye=dict(x=2.3, y=2.3, z=1.1),
        scene_xaxis_nticks=5, scene_yaxis_nticks=5, scene_zaxis_nticks=5,
        font_family="Arial",
        updatemenus=[dict(
            buttons=[
                dict(label="Play", method="animate", args=[sequence, {
                    "frame": {"duration": 50, "redraw": True}, "fromcurrent": True,
                    "transition": {"duration": 50},
                }]),
                dict(label="Pause", method="animate", args=[[None], {
                    "frame": {"duration": 0, "redraw": True}, "mode": "immediate",
                    "transition": {"duration": 0},
                }]),
            ],
            type="buttons", direction="right", x=0, xanchor="left", y=1, yanchor="bottom",
            showactive=False, bordercolor="#C5DDEC", font=dict(color="#005D99", size=12),
        )],
    )
    return figure


def style_cluster_preview(figure, *, is_3d):
    """Keep clusters below the plot, away from markers and native chart controls."""
    if not is_3d:
        axis = dict(gridcolor="#DFEAF3", linewidth=1.2, linecolor="#64809A", zerolinecolor="#B0C7DB",
                    tickfont_color="#254664", title_font_color="#254664")
        figure.update_xaxes(**axis)
        figure.update_yaxes(**axis)
    figure.update_layout(
        title=None, margin=dict(t=66 if is_3d else 28, b=62 if is_3d else 76, l=0, r=0, pad=2),
        legend=dict(
            title_text="", orientation="h", x=.5, xanchor="center", y=-.13 if is_3d else -.2,
            yanchor="top", borderwidth=0, bgcolor="rgba(255,255,255,0)",
            itemsizing="constant", font=dict(family="Arial", size=13, color="#264B68"),
        ),
    )
