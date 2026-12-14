"""Compare the primary expression row (X) with one partner or all other genes."""

from dataclasses import replace
from urllib.parse import quote

import numpy as np
import pandas as pd
import streamlit as st

from . import ssgsea_compare as compare
from .analysis_tabs import _analysis_errors
from .ssgsea_plots import panels

_ACTIVE = "_gene_compare_selection"
_SCAN = "_gene_compare_active_scan"
_PARTNER = "gene_compare_y"


def clear_gene_compare():
    """Detach stale results without evicting other valid entries in the shared cache."""
    st.session_state.pop(_ACTIVE, None)
    st.session_state.pop(_SCAN, None)


def rank_genes(expression: pd.DataFrame, gene: str, method: str = "Spearman"):
    """Rank the full background except X. Each Y has its own finite sample mask."""
    return compare._rank(expression, expression.loc[gene], method, candidate_axis="Y", exclude=gene)


def _swap(x, y):
    st.session_state["gene_primary"] = y
    st.session_state[_PARTNER] = x
    clear_gene_compare()


def _controls(data, tracks, gene):
    options = [name for name in data.expression.index if name != gene]
    default = options[500] if len(options) > 500 else options[0]
    anchor, partner, link, swap = panels(4, minimum=160, alignment="bottom")
    anchor.markdown(f"**X · {gene}**")
    y = compare._choose(partner, "Y · Partner gene", options, _PARTNER, default=default)
    link.link_button("GeneCards", f"https://www.genecards.org/Search/Keyword?queryString={quote(y, safe='')}",
                     icon=":material/open_in_new:", help=f"View {y} on GeneCards", width="stretch")
    swap.button("Swap X and Y", key="gene_compare_swap", width="stretch", on_click=_swap, args=(gene, y),
                help="Make the partner your primary gene for both Compare and Survival.")
    return compare.comparison_controls(
        data, tracks, gene, y, compare._GENE, "Compare all other genes", fixed_axis="X",
    )


def _display_values(choice, samples, tests):
    """Scale axes and medians using each complete gene profile, before pairing.

    Neither the test data nor the cached group medians are modified. A constant
    axis stays in expression units so the other distribution remains usable.
    """
    samples = samples.copy()
    tests = tests.copy()
    units = list(choice.units)
    for i, axis in enumerate("XY"):
        values = samples[axis]
        display = values
        if units[i] != "Expression":
            finite = values[np.isfinite(values)]
            deviation = finite.std(ddof=0)
            if not np.isfinite(deviation) or deviation <= 0:
                units[i] = "Expression"
            else:
                mean = finite.mean()
                display = (values - mean) / deviation
                if axis in tests:
                    table = tests[axis].copy()
                    for column in ("Median_1", "Median_2"):
                        table[f"{column}_original"] = table[column]
                        table[column] = (table[column] - mean) / deviation
                    tests[axis] = table
        samples[f"{axis}_display"] = display
    return replace(choice, units=tuple(units)), samples, tests


def render_gene_compare(data, views, clusters, gene, revision, exports, *, active, controls=None):
    """Only explicit clicks request a full scan. Hidden views just validate CSVs."""
    if not active:
        compare.restore_comparison("gene", data, views, clusters, revision, exports)
        return
    st.session_state.pop(_ACTIVE, None)
    if len(data.expression.index) < 2:
        clear_gene_compare()
        if active:
            st.info("Comparison needs two different genes. The primary gene is still available for Survival.")
        return

    tracks = compare._tracks(views, clusters, data.expression.columns)
    with controls if controls is not None else st.container():
        choice, requested, trend, categories, palette = _controls(data, tracks, gene)
    x, y = data.expression.loc[gene], data.expression.loc[choice.y]
    samples = compare.paired_values(x, y, categories)
    stats, tests = compare.comparison_statistics(choice, samples.loc[samples.Included], categories)

    ranking = None
    # The revision covers the source, gene universe, ordered sample IDs and
    # primary gene. Neither the partner nor the survival endpoint is a scan input.
    key = ("gene-pairwise-finite-exclude-self-v1", revision, gene, choice.scan_method)
    with _analysis_errors("Gene correlation scan"):
        ranking = compare.cached_scan(
            _SCAN, key, requested, data.cache_token,
            lambda: rank_genes(data.expression, gene, choice.scan_method),
        )
    display, samples, tests = _display_values(choice, samples, tests)
    tables = {}
    adjusted = compare.export_comparison(display, samples, stats, tests, ranking, tables)
    compare.save_comparison(display, revision, tables, data, exports)
    if display.units != choice.units:
        axes = " and ".join(axis for axis, unit in zip("XY", display.units, strict=True) if unit == "Expression")
        st.info(f"Z-scores need variation in finite values. Original expression is shown for {axes}.")
    pairs = samples.loc[samples.Included]
    pairs = pairs.assign(X=pairs.X_display, Y=pairs.Y_display)
    compare._show_pair(display, samples, pairs, None, stats, adjusted, ranking, revision, trend, palette, tests,
                       reusable=bool(data.cache_token))
