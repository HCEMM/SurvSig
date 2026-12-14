"""Ontology tab. Only an explicit first run can start a new enrichment query."""

from __future__ import annotations

import re
from pathlib import Path
from time import monotonic
from typing import TYPE_CHECKING

import streamlit as st

from .analysis_ui import analysis_heading, summary_metrics
from .cluster_colors import cluster_palette
from .ontology_custom import CustomGMT
from .ontology_inputs import (
    CLUSTERS,
    COHORT,
    LIST,
    SELECTED,
    Inputs,
    Query,
    audit,
)
from .ontology_reference import GO_ASPECTS, MEDICUS_SOURCE, PATHWAY_DATABASES, load_reference, reference_revision
from .ontology_runs import OntologySession
from .ontology_stats import DEFAULT_MIN_SIZE
from .results_export import CsvResult
from .ssgsea_plots import panels

if TYPE_CHECKING:
    import pandas as pd

    from .analysis_clustering import ClusterResults
    from .cohort import CohortData

_STATE = "_ontology_session"
_CUSTOM = "_ontology_gmt_source"
_ID_TYPES = {"symbols": "HGNC symbols", "entrez": "Entrez IDs"}
_DATABASE_NAMES = {"GO": "Gene Ontology", "REACTOME": "Reactome", "MEDICUS": "KEGG MEDICUS",
                   "KEGG": "KEGG Pathways", "CUSTOM": "Custom gene sets"}
_MAPPER_URL = "https://www.kegg.jp/kegg/mapper/search.html"
_ASPECT_NAMES = {
    "BP": "Biological Process (BP)", "MF": "Molecular Function (MF)",
    "CC": "Cellular Component (CC)", "ALL": "All three aspects (ALL)",
}
_METHODS = {
    "BH": "Benjamini–Hochberg (BH/FDR)", "holm": "Holm", "hochberg": "Hochberg",
    "hommel": "Hommel", "bonferroni": "Bonferroni", "BY": "Benjamini–Yekutieli (BY)", "none": "None",
}


def _scope(data, selected, results, clusters):
    from .ontology_inputs import cluster_members

    groups = cluster_members(results, selected) if clusters else {}
    return Inputs.from_cohort(data, selected, groups)


def _hidden(session, data, selected, results, exports):
    session.prune()
    query = session.current
    if query is None:
        return
    session.current = None
    try:
        if _scope(data, selected, results, bool(query.labels)) != query.inputs:
            return
        for aspect, revision in query.references:
            if aspect == "CUSTOM":
                current = st.session_state[_CUSTOM].revision(st.session_state["ontology_custom_ids"])
            else:
                current = reference_revision(aspect)
            if current != revision:
                return
    except (OSError, KeyError, ValueError, RuntimeError):
        return
    run = session.get(query)
    if run is not None:
        session.current = query
        run.export(exports)


def _choose_groups(data, selected, results):
    clustered = results.gene_clusters_active and results.genes is not None and not results.genes.empty
    if not clustered and st.session_state.get("ontology_view") == CLUSTERS:
        st.session_state["ontology_view"] = LIST
    with st.container(key="ontology-result-switch"):
        view = st.segmented_control(
            "Gene source", [LIST, CLUSTERS], default=LIST, required=True, key="ontology_view",
            label_visibility="collapsed", width="stretch", persist_state="page", disabled=not clustered,
        )
    if not clustered:
        st.caption("Enable gene clustering in Clustering or use a list with cluster labels to compare groups.")
    inputs = _scope(data, selected, results, view == CLUSTERS)
    if view == LIST:
        return inputs, (), COHORT

    groups = dict(inputs.clusters)
    options = tuple(groups)
    if st.session_state.get("_ontology_options") != options:
        st.session_state.pop("ontology_groups", None)
        st.session_state["_ontology_options"] = options
    left, right = panels(minimum=250)
    chosen = left.multiselect(
        "Gene clusters", options, default=options, key="ontology_groups", persist_state="page",
        format_func=lambda label: f"{label} ({len(groups[label]):,})",
    )
    background = right.selectbox(
        "Background", (COHORT, SELECTED), key="ontology_background", persist_state="page",
        help="Both options use genes annotated in the selected database or GO aspect. The selected list includes "
             "genes excluded during clustering and genes in groups hidden here.",
    )
    right.caption("Compare clusters with all measured genes." if background == COHORT else
                  "Compare clusters within the full selected gene list.")
    omitted = len(selected) - sum(map(len, groups.values()))
    if omitted:
        st.info(f"{omitted:,} of {len(selected):,} genes have no group after clustering. "
                "They remain in the full gene list. See Gene mapping and background for details.")
    return inputs, tuple(name for name in options if name in chosen), background


def _reference_controls():
    left, right = panels(minimum=230)
    databases = ["GO"]
    notices = []
    for db in PATHWAY_DATABASES:
        try:
            reference_revision(db)
        except FileNotFoundError:
            if db != "KEGG":
                notices.append(f"{_DATABASE_NAMES[db]} requires a local human reference.")
        except (OSError, ValueError, RuntimeError, KeyError):
            notices.append(f"The local {_DATABASE_NAMES[db]} reference failed validation. Check the installed files.")
        else:
            databases.append(db)
    databases.append("CUSTOM")
    if st.session_state.get("ontology_database", "GO") not in databases:
        st.session_state.pop("ontology_database")
    source = left.selectbox("Database", databases, format_func=_DATABASE_NAMES.get,
                            key="ontology_database", persist_state="page")
    if notices:
        left.caption(" ".join(notices))
    if source == "GO":
        aspect = right.selectbox("GO aspect", tuple(_ASPECT_NAMES), format_func=_ASPECT_NAMES.get,
                                 key="ontology_aspect", persist_state="page")
        return GO_ASPECTS if aspect == "ALL" else (aspect,)
    if source == "CUSTOM":
        right.selectbox("GMT gene identifiers", tuple(_ID_TYPES), format_func=_ID_TYPES.get,
                        key="ontology_custom_ids", persist_state="page")
    elif source == "MEDICUS":
        right.caption(f"Human gene sets from [MSigDB]({MEDICUS_SOURCE}) · C2 CP KEGG MEDICUS. "
                      "Classic KEGG Pathways uses a separate local reference.")
    else:
        right.caption("Human Reactome pathways · all levels" if source == "REACTOME" else "Human KEGG pathways · hsa")
    return (source,)


def _current_session():
    """Streamlit can retain instances of the old class after a source reload.

    Bound methods on those objects still use the old signature and cache layout.
    Invalidate only the analysis snapshot, preserving inputs and the GMT upload.
    """
    session = st.session_state.get(_STATE)
    if session is not None and not isinstance(session, OntologySession):
        st.session_state.pop(_STATE, None)
        return None
    return session


def _update_upload(*, clear=False):
    session = _current_session()
    if session is not None:
        session.forget_custom()
    st.session_state.pop(_CUSTOM, None)
    uploaded = st.session_state.get("ontology_gmt")
    if not clear and uploaded is not None:
        st.session_state[_CUSTOM] = CustomGMT(uploaded.name, uploaded.getvalue())


def _custom_reference():
    upload, guide = panels(minimum=260)
    uploaded = upload.file_uploader("Upload gene sets (GMT)", type=["gmt"], max_upload_size=10,
                                    key="ontology_gmt", on_change=_update_upload)
    guide.caption("One set per line, no header. Separate the set name, description and each gene with tabs. "
                  "The GMT file stays in this session and defines the reference for your selected genes.")
    example = Path(__file__).with_name("guide") / "example.gmt"
    guide.download_button("Example GMT (HGNC symbols)", data=example.read_bytes(), file_name="example.gmt",
                          mime="text/plain", on_click="ignore", icon=":material/download:", key="ontology_gmt_example")
    source = st.session_state.get(_CUSTOM)
    if source is None:
        return None
    if uploaded is None:
        upload.text(f"Using retained upload · {source.name}")
        upload.button("Clear retained GMT", on_click=_update_upload, kwargs={"clear": True})
    try:
        ref = source.load(st.session_state["ontology_custom_ids"])
    except ValueError as error:
        st.warning(str(error))
        return None
    info = dict(ref.metadata)
    st.caption(f"**{info['GeneSets']:,} of {info['InputSets']:,} sets** retained · {len(ref.gene_ids):,} unique IDs · "
               f"{info['UnmappedEntries']:,} unmapped entries · {info['DuplicatePairs']:,} duplicate pairs removed · "
               f"{info['EmptySets']:,} empty sets skipped")
    return ref


@st.fragment
def _mapper(genes, clusters=(), labels=()):
    """Manual handoff of the input symbols, independent of local pathway coverage."""
    with st.expander("KEGG Mapper Search", key="ontology_mapper", on_change="rerun") as panel:
        if not panel.open:
            return
        filename = "gene_list"
        if labels:
            if st.session_state.get("ontology_mapper_group", labels[0]) not in labels:
                st.session_state.pop("ontology_mapper_group")
            group = st.selectbox("Gene cluster", labels, key="ontology_mapper_group")
            genes = dict(clusters)[group]
            filename = "cluster_" + re.sub(r"[^a-zA-Z0-9_-]+", "_", group)[:64]
        st.caption(f"Copy {len(genes):,} input symbols or download the list. In KEGG Mapper, select hsa and paste "
                   "the symbols to find pathways. SurvSig sends no genes to KEGG. This lookup runs separately "
                   "from local enrichment tests.")
        symbols = "\n".join(genes)
        st.code(symbols, language=None, height=180)
        with st.container(horizontal=True):
            st.download_button("Download symbols (TXT)", data=symbols + "\n", mime="text/plain",
                               file_name=f"kegg_mapper_{filename}.txt", key="ontology_mapper_txt", on_click="ignore")
            st.link_button("Open KEGG Mapper Search", _MAPPER_URL, icon=":material/open_in_new:")


def _model_controls():
    with st.popover("Enrichment settings", icon=":material/tune:"):
        left, right = panels(minimum=250)
        method = left.selectbox("P-value adjustment", tuple(_METHODS), format_func=_METHODS.get,
                                key="ontology_method", persist_state="page")
        minimum = right.number_input("Minimum term size", 1, 1000, DEFAULT_MIN_SIZE, step=1,
                                     key="ontology_minimum", persist_state="page")
        maximum = right.number_input("Maximum term size", 1, 1000, 500, step=1,
                                     key="ontology_maximum", persist_state="page")
        st.caption("Size counts unique genes in the annotated background. A term needs at least one overlap. "
                   "Adjust p-values separately for each group and database or GO aspect before filtering.")
    return method, minimum, maximum


def _mapping_info(query, mapping):
    counts, frame = mapping.counts, mapping.mapping
    chosen = frame[frame["In query"]]
    annotated = chosen.loc[chosen["Mapping"] == "Annotated", "Symbol"].nunique()
    mapped = chosen.loc[chosen["Mapping"] != "Unmapped", "Symbol"].nunique()
    backgrounds = counts[["Ontology", "N"]].drop_duplicates()
    metrics = {"Input genes": chosen.Symbol.nunique(), "Mapped genes": mapped, "Annotated genes": annotated}
    for row in backgrounds.itertuples():
        label = "Background IDs" if len(backgrounds) == 1 else f"{row.Ontology} background IDs"
        metrics[label] = row.N
    summary_metrics("ontology-summary", metrics, minimum=150 if len(backgrounds) > 1 else 130)
    st.caption(f"{query.background} · {len(query.universe):,} genes before mapping · "
               f"Reference {' / '.join(counts.Release.unique())}")
    with st.expander("Gene mapping and background", key="ontology_mapping", on_change="rerun") as panel:
        if panel.open:
            st.caption("Mapped and annotated counts refer to input symbols. For ALL, a symbol counts once "
                       "across the three aspects. Each test uses distinct annotated Entrez IDs in the group (n) "
                       "and in its background (N). A blank cluster indicates a gene omitted by Clustering.")
            st.dataframe(counts.loc[:, :"Status"].drop(columns=["Revision", "Release"]), hide_index=True)
            st.dataframe(frame, hide_index=True)
    ineligible = counts[counts.Status != "Eligible"]
    if not ineligible.empty:
        st.info("Skipped groups · " + " · ".join(
            f"{r.Ontology} / {r.Cluster} — {r.Status}" for r in ineligible.head(6).itertuples()))
    return ineligible.shape[0] < len(counts)


def _cutoffs():
    p, q = panels(minimum=175)
    p_cutoff = p.selectbox("P cutoff", [0.001, 0.01, 0.05], index=2, key="ontology_p", persist_state="page",
                           help="Both raw and adjusted p-values must pass this cutoff.")
    q_cutoff = q.selectbox("Q cutoff", [0.1, 0.2, 0.3, 0.4, 0.5], index=1, key="ontology_q", persist_state="page",
                           help="Separate Storey q-value estimated from all raw p-values within each family.")
    return p_cutoff, q_cutoff


@st.fragment
def _results(table, key, run):
    st.subheader("Results", anchor=False)
    left, right = panels(minimum=240)
    passes = bool(table.passes_filters.any())
    view = left.segmented_control("Show results", ["Passing filters", "All tested"], required=True,
                                  default="Passing filters" if passes else "All tested",
                                  key=f"ontology_rows_{key}", label_visibility="collapsed", width="stretch")
    text = right.text_input("Search term or ID", key=f"ontology_find_{key}", placeholder="Search term or ID",
                            label_visibility="collapsed").strip()
    rows = table[table.passes_filters] if view == "Passing filters" else table
    if text:
        rows = rows[rows.Description.str.contains(text, case=False, regex=False) |
                    rows.ID.str.contains(text, case=False, regex=False)]
    if rows.empty:
        st.caption("No matches. Check the search text or show all tested terms.")
        return
    rows = rows.sort_values(["p.adjust", "pvalue", "ID"], kind="stable")
    st.caption(f"{len(rows):,} {'row' if len(rows) == 1 else 'rows'} · "
               "Select a row to inspect overlapping genes in each group.")
    # Native lazy dataframes disable row selection. Keep the search global,
    # and send only one selectable page of short columns to the browser.
    limit, total = 250, len(rows)
    if total > limit:
        start = st.selectbox(
            "Results page", range(0, total, limit),
            format_func=lambda i: f"{i + 1:,}–{min(i + limit, total):,} of {total:,}",
            key=f"ontology_page_{key}_{total}",
            help="Search covers every result. Sorting in the table applies to the displayed page.",
        )
        rows = rows.iloc[start:start + limit]
    source = table.Ontology.iat[0]
    names = {"MEDICUS": ["Description"], "CUSTOM": ["ID"]}.get(source, ["ID", "Description"])
    columns = ["Cluster", "Ontology", *names, "Count", "GeneRatio", "BgRatio",
               "pvalue", "p.adjust", "qvalue", "passes_filters"]
    if source == "MEDICUS":
        columns.append("ID")
    # Changing a page, sort order or query must not display a different term
    # under an old selected row number.
    page_id = hash((run.started, tuple(rows.index)))
    selection = st.dataframe(
        rows[columns], hide_index=True, on_select="rerun", selection_mode="single-row",
        key=f"ontology_terms_{key}_{page_id}",
        column_config={name: st.column_config.NumberColumn(format="%.4g") for name in
                       ("pvalue", "p.adjust", "qvalue", "GeneRatio", "BgRatio")},
    )
    positions = selection.selection.rows
    if positions and positions[0] < len(rows):
        term = rows.iloc[positions[0]]
        st.text(term.ID if term.ID == term.Description else f"{term.ID} · {term.Description}")
        details = run.expanded(table[(table.ID == term.ID) & (table.Ontology == term.Ontology)])
        st.dataframe(details[["Cluster", "Count", "n", "M", "N", "p.adjust",
                              "passes_filters", "geneID", "EntrezID"]], hide_index=True)


def _output(run, results):
    from .ontology_plots import render_plots, select_terms

    query = run.query
    table = run.summary
    below, above = run.settings[["BelowMinSize", "AboveMaxSize"]].sum()
    if below or above:
        st.caption(f"Overlapping terms excluded by size, counted per group · "
                   f"{below:,} below {run.minimum:,} genes · {above:,} above {run.maximum:,} genes")
    if table.empty:
        st.info("No overlapping terms met the size limits. Check the annotated background and enrichment settings.")
        return
    if not table.q_filter_applied.all():
        st.warning("Some groups or aspects have no valid q-value estimate. Only the p-value filters apply "
                   "to those tests. See q_filter_applied in the CSV.")
    if len(query.references) > 1:
        aspect = st.segmented_control("Display GO aspect", ["ALL", *GO_ASPECTS], default="ALL", required=True,
                                      key="ontology_display_aspect")
        if aspect != "ALL":
            table = table[table.Ontology == aspect]
    top_panel, order_panel = panels(minimum=180)
    top = top_panel.slider("Top terms per cluster" if query.labels else "Top terms", 1, 25, 10,
                           key="ontology_top", persist_state="page")
    order = order_panel.selectbox("Order by", ["GeneRatio", "BgRatio", "pvalue", "p.adjust", "qvalue", "Count"],
                                  key="ontology_order", persist_state="page")
    passing = int(table.passes_filters.sum())
    ids = select_terms(table, clusters=query.labels, top=top, order=order) if passing else ()
    st.markdown(f"**{len(table):,}** {'test' if len(table) == 1 else 'tests'} · **{passing:,}** passing filters · "
                f"**{len(ids):,}** plotted {'term' if len(ids) == 1 else 'terms'}")
    key = query.filename
    if passing:
        display = table.copy(deep=False)
        if query.labels:
            display.attrs["cluster_palette"] = cluster_palette(results.genes["Cluster"], axis="gene")
        render_plots(display, ids=ids, clusters=query.labels, method=run.method, key=key)
    else:
        st.info("No terms passed the current filters. All tested terms are available below.")
    if not table.empty:
        if query.references[0][0] == "CUSTOM":
            key += "_" + query.references[0][1]
        _results(table, key, run)


def render_ontology(data: CohortData, results: ClusterResults, selected: pd.DataFrame | None,
                    exports: dict[str, CsvResult], *, active: bool) -> None:
    session = _current_session()
    if not active and (session is None or session.current is None):
        return
    genes = tuple(selected.index.unique()) if selected is not None else ()
    if active:
        analysis_heading("Ontology", f"**{data.cohort}** · {len(data.expression.columns):,} samples · "
                         f"{len(genes):,} selected genes")
    if len(genes) < 10:
        st.session_state.pop(_STATE, None)
        if active:
            st.info("For enrichment, select at least 10 genes in Genes Handling or Gene Set Finder, "
                    "or select Demo under Gene source.")
            if genes:
                _mapper(genes)
        return
    if not active:
        _hidden(session, data, genes, results, exports)
        return
    if session is None:
        session = st.session_state[_STATE] = OntologySession()
    session.current = None
    inputs, labels, background = _choose_groups(data, genes, results)
    if inputs.clusters and not labels:
        st.info("Select at least one gene cluster.")
        return
    aspects = _reference_controls()
    _enrichment(session, inputs, labels, background, aspects, results, exports)
    _mapper(genes, inputs.clusters, labels)


def _enrichment(session, inputs, labels, background, aspects, results, exports):
    try:
        if aspects == ("CUSTOM",):
            custom = _custom_reference()
            if custom is None:
                return
            refs = (custom,)
        else:
            refs = tuple(load_reference(aspect) for aspect in aspects)
        if aspects == ("MEDICUS",):
            info = dict(refs[0].metadata)
            st.caption(f"**{len(refs[0].term_ids):,} sets** · {info['Attribution']} "
                       f"[CC BY-SA 4.0]({info['License']})")
        if len({ref.revision for ref in refs}) != 1:
            st.warning("The GO reference changed while loading. Reopen Ontology to use one consistent release.")
            return
    except FileNotFoundError:
        st.error("The local annotation files are missing. Install the reference with "
                 "scripts/build_ontology_reference.py as described in the README.")
        return
    except (OSError, RuntimeError, ValueError, KeyError) as error:
        st.error(f"The local {', '.join(aspects)} reference could not be opened. {error}")
        return
    query = Query(inputs, background, labels, tuple((ref.aspect, ref.revision) for ref in refs))
    previous = session.get(query)
    if previous is not None:
        mapping = previous.mapping
    elif session.preview is not None and session.preview[0] == query:
        mapping = session.preview[1]
    else:
        mapping = audit(query, refs)
        session.preview = (query, mapping, monotonic())
    actions = st.container(horizontal=True, vertical_alignment="center")
    eligible = _mapping_info(query, mapping)
    with actions:
        method, minimum, maximum = _model_controls()
        requested = st.button("Run enrichment", type="primary", key="ontology_apply",
                              disabled=not eligible or minimum > maximum)
    if minimum > maximum:
        st.warning("Minimum term size cannot exceed maximum term size. Check Enrichment settings.")
        return
    if not eligible or (previous is None and not requested):
        return
    cutoffs = _cutoffs()
    run = session.apply(query, refs, mapping, method, maximum, cutoffs, requested=requested, minimum=minimum)
    if run is not None:
        run.export(exports)
        _output(run, results)

