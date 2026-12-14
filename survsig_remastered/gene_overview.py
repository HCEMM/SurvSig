"""Show exactly how the ordered input becomes a selected list and gene clusters."""

from dataclasses import dataclass
from hashlib import sha256
from pickle import dumps
from time import monotonic
from urllib.parse import quote

import pandas as pd
import streamlit as st

from .analysis_ui import analysis_heading, download_tables, summary_metrics
from .cache_policy import ML_CACHE_TTL_SECONDS
from .cluster_colors import cluster_palette
from .gene_input import GeneSelection
from .results_export import CsvResult


@dataclass(frozen=True)
class GeneOverview:
    report: pd.DataFrame
    genes: pd.DataFrame
    clusters: pd.DataFrame
    exclusions: pd.DataFrame
    summary: pd.DataFrame
    measured_samples: int
    sample_count: int
    prepared: bool


def _exclusions(report, genes, omitted):
    skipped = report.loc[report.Status != "Selected", ["Input", "Status", "Source", "Row", "Symbol"]]
    records = [
        ("Input", value, status, source, str(row), symbol)
        for value, status, source, row, symbol in skipped.itertuples(index=False, name=None)
    ]
    records.extend(("Clustering", gene, reason, "", "", gene) for gene, reason in
                   zip(genes.Gene, genes.Clustering, strict=True) if reason not in ("Used", "Not run"))
    records.extend(("Sample", name, "No measurements for selected genes", "", "", "") for name in omitted)
    return pd.DataFrame(records, columns=["Stage", "Entry", "Reason", "Source", "Row", "Symbol"])


def build_overview(selection: GeneSelection, results, samples: pd.Index) -> GeneOverview:
    """Combine lightweight metadata only. Never inspect a second copy of the expression matrix."""
    report = selection.measured_report()
    selected = selection.selected
    index = selected.index if selected is not None else pd.Index([], dtype=str)
    measured = selected.columns if selected is not None else samples[:0]
    # When no name matched the cohort there is no expression panel to assess.
    omitted = samples[~samples.isin(measured)] if selection.mapping.resolved else samples[:0]
    included = report[report.Status.isin(["Selected", "Duplicate"])]
    names = included.groupby("Symbol", sort=False).Input.agg(lambda group: ", ".join(dict.fromkeys(group)))
    first = report.loc[report.Status == "Selected"].set_index("Symbol")
    used = results.processed.columns if results.processed is not None else pd.Index([])
    prepared = results.processed is not None or bool(results.exclusions)
    active = (results.genes["Cluster"].astype(str) if results.gene_clusters_active and results.genes is not None
              else pd.Series(dtype=str))
    genes = pd.DataFrame({
        "Gene": index, "Input names": names.reindex(index).to_numpy(),
        "Mapping": first.Mapping.reindex(index).to_numpy(),
        "Input cluster": first["Input cluster"].reindex(index).to_numpy(),
        "Active cluster": active.reindex(index, fill_value="").to_numpy(),
        "Clustering": ["Used" if gene in used else results.exclusions.get(gene, "Not run") for gene in index],
    })
    # A direct name and an alias can contribute to one selected gene, in either order.
    corrected = included.loc[included.Mapping == "Corrected", "Symbol"]
    genes.loc[genes.Gene.isin(corrected), "Mapping"] = "Corrected"
    clusters = genes.loc[genes["Active cluster"] != "", ["Gene", "Active cluster"]].rename(
        columns={"Active cluster": "Cluster"})
    report["Active cluster"] = report.Symbol.map(active).fillna("")
    report["Clustering"] = report.Symbol.map(genes.set_index("Gene").Clustering).fillna("")
    report.loc[report.Status != "Selected", ["Clustering", "Active cluster"]] = ""
    summary = pd.DataFrame({
        "Stage": ["Input names", "Identified names", "Selected genes", "In Clustering", "Gene clusters"],
        "Count": [report.Name.ne("").sum(), report.Mapping.isin(["Exact", "Corrected", "Missing"]).sum(),
                  len(genes), len(used), active.nunique()],
    })
    return GeneOverview(report, genes, clusters, _exclusions(report, genes, omitted), summary,
                        len(measured), len(samples), prepared)


def register_overview(view, exports):
    if not view.genes.empty:
        exports["gene_list.csv"] = CsvResult(view.genes.Gene, index=False, header=False)
    if not view.clusters.empty:
        exports["gene_clusters_upload.csv"] = CsvResult(view.clusters, index=False)
    exports["gene_mapping.csv"] = CsvResult(view.report, index=False)
    exports["gene_processing.csv"] = CsvResult(view.summary, index=False)
    if not view.exclusions.empty:
        exports["gene_exclusions.csv"] = CsvResult(view.exclusions, index=False)


def _cached_overview(selection, results, samples):
    # Reuse the current view across unrelated page reruns and hidden-tab ZIP registration.
    state = "_genes_overview"
    selected = selection.selected
    report_key = selection.mapping.revision or selection.mapping.report
    payload = (report_key, samples,
               None if selected is None else (selected.index, selected.columns),
               results.processed.columns if results.processed is not None else None,
               results.genes, results.gene_clusters_active, results.exclusions)
    key = sha256(dumps(payload, protocol=5)).digest()
    cached = st.session_state.get(state)
    if cached and cached[0] == key and monotonic() - cached[1] < ML_CACHE_TTL_SECONDS:
        return cached[2]
    st.session_state.pop(state, None)
    view = build_overview(selection, results, samples)
    if sum(t.memory_usage(deep=True).sum() for t in (view.genes, view.report, view.exclusions,
                                                     view.clusters)) <= 8 * 1024**2:
        st.session_state[state] = key, monotonic(), view
    return view


def _summary(view):
    st.subheader("Gene processing summary", anchor=False)
    counts = dict(view.summary.itertuples(index=False, name=None))
    if not view.prepared:
        counts["In Clustering"] = None
    summary_metrics("handling-summary", counts, minimum=110)
    corrections = view.report.loc[view.report.Mapping == "Corrected", "Name"].nunique()
    pending = (view.report.loc[view.report.Status == "Ambiguous", "Name"].nunique()
               + view.report.loc[view.report.Status == "Cluster conflict", "Symbol"].nunique())
    st.caption(f"{corrections:,} corrected names · {pending:,} pending decision{'s' if pending != 1 else ''} · "
               f"{view.measured_samples:,} of {view.sample_count:,} samples with measurements")
    if len(view.genes):
        details = []
        if view.measured_samples < view.sample_count:
            details.append(f"{view.sample_count - view.measured_samples:,} samples have no measurements for "
                           "any selected gene. They remain in the sidebar selection.")
        if not view.prepared:
            details.append("Clustering requires at least 8 samples." if view.measured_samples < 8
                           else "Clustering results are unavailable for this selection.")
        for reason, count in view.genes.Clustering.value_counts().items():
            if reason in ("Incomplete expression", "Zero variance"):
                noun = "gene" if count == 1 else "genes"
                details.append(f"Clustering omitted {count:,} {noun} with {reason.lower()}.")
        if details:
            st.info(" ".join(details) + " See Samples and exclusions.")


_DOWNLOADS = {
    "gene_list.csv": "Selected gene list",
    "gene_clusters_upload.csv": "Active gene clusters",
    "gene_mapping.csv": "Full mapping report",
    "gene_processing.csv": "Processing summary",
    "gene_exclusions.csv": "Exclusions",
}


def _matches(table, fields, search):
    if not search:
        return table
    match = pd.Series(False, index=table.index)
    for field in fields:
        match |= table[field].astype(str).str.contains(search, regex=False, case=False, na=False)
    return table.loc[match]


@st.fragment
def _details(view):
    with st.expander("Samples and exclusions", key="gh_details", on_change="rerun") as panel:
        if not panel.open:
            return
        st.caption("The first two steps count names, including repeats. Identified names include known "
                   "symbols absent from this cohort. Selected genes count unique measured symbols.")
        fields = st.grid(2, min_column_width=190)
        stage = fields.cell().selectbox("Inspect stage", ["Exclusions", *view.summary.Stage], key="gh_stage")
        query = fields.cell().text_input("Search entries", key="gh_review_find")
        if stage == "Exclusions":
            if view.exclusions.empty:
                st.success("All selected genes and samples were retained.")
                return
            counts = view.exclusions.Reason.value_counts()
            st.caption(" · ".join(f"{r} ({n:,})" for r, n in counts.items()))
            rows = view.exclusions
        elif stage == "Input names":
            rows = view.report
        elif stage == "Identified names":
            rows = view.report[view.report.Mapping.isin(["Exact", "Corrected", "Missing"])]
        elif stage == "Selected genes":
            rows = view.genes
        elif stage == "In Clustering":
            rows = view.genes[view.genes.Clustering == "Used"]
        else:
            rows = view.clusters
        st.dataframe(_matches(rows, rows.columns, query.strip()), hide_index=True, width="stretch")


def _cluster_table(genes, field):
    counts = genes[field].value_counts(sort=False).rename_axis("Cluster").reset_index(name="Genes")
    counts = counts[counts.Cluster != ""]
    colors = cluster_palette(counts.Cluster, axis="gene")
    # Keep colors from Clustering even when the displayed list is filtered.
    st.dataframe(counts.style.map(lambda value: f"color:{colors[value]};font-weight:bold", subset=["Cluster"]),
                 hide_index=True, width="stretch", height=min(220, 38 + 35 * len(counts)))
    return counts.Cluster.tolist()


@st.fragment
def _table(view):
    genes = view.genes
    clustered = not view.clusters.empty
    has_input = genes["Input cluster"].ne("").any()
    if not clustered and not has_input:
        st.session_state.pop("gh_view", None)
    with st.container(key="handling-result-switch"):
        mode = st.segmented_control("Show genes", ["Gene List", "Gene Clusters"], default="Gene List",
                                    key="gh_view", required=True, width="stretch", label_visibility="collapsed",
                                    disabled=not (clustered or has_input), persist_state="page")
    field = "Active cluster" if clustered else "Input cluster"
    clusters = []
    if mode == "Gene Clusters" and (clustered or has_input):
        st.caption("Active gene clusters from Clustering" if clustered else
                   "Uploaded assignments only. Gene clustering is currently inactive.")
        clusters = _cluster_table(genes, field)
        if has_input and clustered:
            st.caption("Input cluster shows the uploaded assignment before expression filtering.")
    elif not clustered and not has_input:
        st.caption("Use a grouped upload or enable gene clustering in Clustering to compare groups.")
    filters = st.grid(3 if clusters else 2, min_column_width=190, vertical_alignment="bottom")
    search = filters.cell().text_input("Search gene or alias", key="gh_find", placeholder="Gene or input name")
    statuses = list(dict.fromkeys([*genes.Mapping.unique(), *genes.Clustering.unique()]))
    if st.session_state.get("gh_status", "All") not in ["All", *statuses]:
        st.session_state.pop("gh_status", None)
    status = filters.cell().selectbox("Status", ["All", *statuses], key="gh_status")
    rows = _matches(genes, ["Gene", "Input names"], search.strip())
    if status != "All":
        rows = rows[(rows.Mapping == status) | (rows.Clustering == status)]
    if clusters:
        if st.session_state.get("gh_group") not in [None, *clusters]:
            st.session_state.pop("gh_group", None)
        chosen = filters.cell().selectbox("Cluster", [None, *clusters], key="gh_group",
                                           format_func=lambda label: label if label is not None else "All")
        if chosen is not None:
            rows = rows[rows[field] == chosen]
        else:
            rows = rows[rows[field] != ""].sort_values(field, kind="stable")
    if not has_input:
        rows = rows.drop(columns="Input cluster")
    if not clustered:
        rows = rows.drop(columns="Active cluster")
    st.caption(f"{len(rows):,} of {len(genes):,} selected genes · Filters only affect this table.")
    if rows.empty:
        st.info("No matches for these filters.")
        choice = None
    else:
        event = st.dataframe(rows.reset_index(drop=True), hide_index=True, width="stretch",
                             key="gh_rows", on_select="rerun", selection_mode="single-row")
        positions = event.selection.rows
        choice = rows.Gene.iloc[positions[0]] if positions and positions[0] < len(rows) else None
    with st.container(horizontal=True, vertical_alignment="center"):
        if choice:
            st.link_button("GeneCards", f"https://www.genecards.org/Search/Keyword?queryString={quote(choice, safe='')}",
                           icon=":material/open_in_new:")
            st.write(choice)
        else:
            st.caption("Select a gene to open GeneCards.")


def render_overview(selection, results, samples, exports, *, header, context=""):
    if header is not None:
        with header:
            tools = analysis_heading("Genes Handling", context, actions=True)
    if selection is None or selection.mapping.report.empty:
        st.session_state.pop("_genes_overview", None)
        return
    view = _cached_overview(selection, results, samples)
    register_overview(view, exports)
    if header is None:
        return
    with tools:
        download_tables("handling", [(label, name, exports[name]) for name, label in _DOWNLOADS.items()
                                     if name in exports])
    with header:
        _summary(view)
    _details(view)
    if view.genes.empty:
        st.info("No genes are available for this selection. Review the input and exclusions above.")
    else:
        _table(view)
