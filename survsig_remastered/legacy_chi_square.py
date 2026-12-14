"""Adapt the existing chi-square tab to current NumPy and Plotly APIs."""

from functools import lru_cache
from types import SimpleNamespace

import plotly.express as px
import plotly.graph_objects as go
import streamlit as st

from .expression_heatmap import _bind


def _category_count(values):
    # The legacy expression obtains a NumPy array with one category count.
    return int(values.item())


class _ContingencyFigure(go.Figure):
    def update_layout(self, dict1=None, overwrite=False, **updates):
        colorbar = updates.get("coloraxis_colorbar")
        if colorbar and "titlefont" in colorbar:
            colorbar = dict(colorbar)
            colorbar["title"] = {"font": colorbar.pop("titlefont")}
            updates["coloraxis_colorbar"] = colorbar
        return super().update_layout(dict1, overwrite, **updates)


def _imshow(*args, **kwargs):
    return _ContingencyFigure(px.imshow(*args, **kwargs))


@lru_cache(maxsize=1)
def chi_square_callback():
    from Scripts.chi_sqrt_test import chi_sqrt_test
    from Scripts.plotly_plots import plot_heatmap

    heatmap = _bind(plot_heatmap, px=SimpleNamespace(imshow=_imshow))
    adapted = _bind(chi_sqrt_test.__wrapped__, int=_category_count, plot_heatmap=heatmap)
    return st.fragment(adapted)
