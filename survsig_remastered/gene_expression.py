"""Single-gene views for the full, globally filtered expression cohort."""

from hashlib import sha256
from urllib.parse import quote

import numpy as np
import pandas as pd
import streamlit as st

from .analysis_tabs import LegacyViews, _analysis_errors
from .analysis_ui import analysis_heading
from .cohort import CohortData
from .numerical_cache import _content_key
from .results_export import CsvResult
from .ssgsea_compare_plots import export_figure, group_plot
from .ssgsea_plots import (
    follow_annotation,
    group_color_settings,
    group_labels,
    group_palette,
    panels,
    sample_tracks,
    show_plot,
)


def expression_revision(data: CohortData, gene: str) -> str:
    """Subtype filters keep the source token, while endpoint changes keep the expression."""
    expression = data.expression
    identity = (
        "gene-v1", data.cohort, data.cache_token, tuple(expression.index),
        tuple(expression.columns), gene,
    )
    if not data.cache_token:
        # Never reuse an unversioned all-gene scan. Small X profiles are safe to hash.
        identity += (_content_key(expression.loc[[gene]]),)
    return sha256(repr(identity).encode()).hexdigest()


def _primary_gene(data, selected):
    options = data.expression.index
    if st.session_state.get("gene_primary") not in options:
        st.session_state.pop("gene_primary", None)
    default = options.get_loc("TP53") if "TP53" in options else 0
    row = st.container(horizontal=True, vertical_alignment="bottom")
    gene = row.selectbox(
        "Primary gene", options.tolist(), index=int(default), key="gene_primary", persist_state="page",
        help="Used for Survival and as the X axis in Compare. Search all genes in the selected cohort.",
    )
    with row:
        if selected is not None and not selected.empty:
            shortlist = selected.index.intersection(options, sort=False).tolist()
            if shortlist:
                with st.popover(f"From gene list ({len(shortlist):,})", icon=":material/list:"):
                    item = st.selectbox("Selected genes", shortlist, key="gene_shortlist")
                    st.button("Use as primary gene", key="gene_use_shortlist", on_click=st.session_state.update,
                              args=({"gene_primary": item},))
        st.link_button("GeneCards", f"https://www.genecards.org/Search/Keyword?queryString={quote(gene, safe='')}",
                       icon=":material/open_in_new:")
    return gene


@st.fragment
def _distribution(values, annotations, clusters):
    """Expand on demand and keep the original measurement scale, even in Z-score Compare."""
    with st.expander("Expression distribution and sample values", key="gene_distribution",
                     on_change="rerun") as panel:
        if not panel.open:
            return
        finite = values[np.isfinite(values)]
        chart, table = panels(minimum=350)
        with table:
            st.markdown(f"**{values.name}** · {len(finite):,} of {len(values):,} finite measurements")
            st.dataframe(values.rename("Expression").rename_axis("Sample ID").to_frame(),
                         height=405, width="stretch")
        if finite.empty:
            chart.info("No finite expression values for this gene.")
            return
        with chart:
            tracks = sample_tracks(annotations, clusters, finite.index)
            key = "gene_distribution_field"
            annotation = follow_annotation(key, tracks)
            options = ["Monochrome", *(c for c in tracks if c not in {"Time", "Status", "Sample ID", "Monochrome"}
                                        and tracks[c].notna().any())]
            if st.session_state.get(key) not in options:
                st.session_state.pop(key, None)
            field = st.selectbox("Color by", options, index=options.index(annotation) if annotation in options else 0,
                                 key=key, persist_state="page")
            labels = group_labels(tracks[field]) if field != "Monochrome" else None
            defaults = group_palette(field, labels) if labels is not None else {field: "#00AAF0"}
            colors = group_color_settings(defaults, field, scope="gene_distribution")
            figure = group_plot(finite, f"{values.name} · Expression", labels, colors, [], pd.DataFrame(), None)
            show_plot(figure, "distribution", scope="gene", exporter=export_figure)


def render_gene_expression(
    data: CohortData, views: LegacyViews, clusters: pd.DataFrame | None, selected: pd.DataFrame | None,
    exports: dict[str, CsvResult], *, active: bool,
) -> None:
    """The main tab does not require an input gene list, clustering or ssGSEA scoring."""
    gene = st.session_state.get("gene_primary")
    if not active and gene is None:
        return

    from .gene_compare import clear_gene_compare, render_gene_compare
    from .gene_survival import (
        clear_gene_survival,
        render_gene_survival,
        survival_available,
    )

    expression = data.expression
    view = controls = None
    if active:
        analysis_heading("Single Gene", f"**{data.cohort}** · {expression.shape[1]:,} samples · "
                         f"{len(expression):,} measured genes")
        if len(expression.index):
            gene = _primary_gene(data, selected)
            if len(expression.columns) >= 8:
                default = "Survival" if survival_available(data) else "Compare"
                with st.container(key="gene-result-switch"):
                    view = st.segmented_control(
                        "Result view", ["Survival", "Compare"], required=True, default=default,
                        key="gene_view", persist_state="page", width="stretch", label_visibility="collapsed",
                    )
                controls = st.container()
            values = expression.loc[gene].astype(float)
            st.caption(f"{np.isfinite(values).sum():,} of {len(values):,} samples have a finite {gene} measurement.")
            with _analysis_errors("Expression distribution"):
                _distribution(values, views.heatmap_annotations, clusters)
        else:
            st.info("This cohort has no genes available for expression analysis.")
        if len(expression.columns) < 8:
            st.warning("Gene Survival and Compare require at least 8 selected samples.")
    if gene not in expression.index or len(expression.columns) < 8:
        clear_gene_compare()
        clear_gene_survival()
        return

    revision = expression_revision(data, gene)
    with _analysis_errors("Gene Survival"):
        render_gene_survival(data, gene, revision, exports, active=view == "Survival", controls=controls)
    with _analysis_errors("Gene Compare"):
        render_gene_compare(data, views, clusters, gene, revision, exports, active=view == "Compare", controls=controls)
