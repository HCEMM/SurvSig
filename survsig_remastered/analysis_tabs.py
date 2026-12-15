"""Streamlit analysis tabs backed by the common, filtered cohort."""

from __future__ import annotations

from contextlib import contextmanager
from dataclasses import dataclass
from pathlib import Path
from typing import TYPE_CHECKING

import pandas as pd
import streamlit as st

from .clustering_welcome import render_clustering_welcome
from .expression_heatmap import _bind
from .gene_input import GeneSelection, select_input
from .gene_overview import render_overview
from .gene_subset import clear_gene_subset
from .results_export import CsvResult, render_result_download

if TYPE_CHECKING:
    from streamlit.delta_generator import DeltaGenerator

    from .analysis_clustering import ClusterResults
    from .cohort import CohortData


# The legacy endpoint selector exposed only the chosen Time and Status.
TCGA_SOURCE_ENDPOINT_COLUMNS = (
    "OS",
    "OS.time",
    "DSS",
    "DSS.time",
    "DFI",
    "DFI.time",
    "PFI",
    "PFI.time",
)
_MAX_EXTRA_TRACK_CATEGORIES = 40

# Scripts.multivariate_analysis drops these fields by name, even when a cohort
# has no usable values for one of them.
TCGA_UNUSED_COX_FIELDS = (
    "type",
    "age_at_initial_pathologic_diagnosis",
    "gender",
    "race",
    "initial_pathologic_dx_year",
    "menopause_status",
    "birth_days_to",
    "vital_status",
    "tumor_status",
    "last_contact_days_to",
    "death_days_to",
    "cause_of_death",
    "new_tumor_event_type",
    "new_tumor_event_site",
    "new_tumor_event_site_other",
    "new_tumor_event_dx_days_to",
    "treatment_outcome_first_course",
    "margin_status",
    "residual_tumor",
    "Redaction",
)


@dataclass(frozen=True)
class LegacyViews:
    annotations: pd.DataFrame
    clinical: pd.DataFrame
    cancer_type: str | None
    heatmap_annotations: pd.DataFrame


def _heatmap_annotations(
    cohort: str, aligned: pd.DataFrame, legacy_annotations: pd.DataFrame
) -> pd.DataFrame:
    from .lung import LUNG_HEATMAP_ANNOTATIONS
    from .tcga import TCGA_HEATMAP_ANNOTATIONS

    candidates = (
        TCGA_HEATMAP_ANNOTATIONS
        if cohort == "TCGA"
        else LUNG_HEATMAP_ANNOTATIONS.get(cohort, {})
    )
    extras = {
        name: aligned[source]
        for name, source in candidates.items()
        if name not in legacy_annotations
        and source in aligned
        and 0 < aligned[source].nunique() <= _MAX_EXTRA_TRACK_CATEGORIES
    }
    return legacy_annotations.assign(**extras)


def legacy_views(data: CohortData) -> LegacyViews:
    """Adapt identifiers and aliases without widening the selected sample set."""
    samples = data.expression.columns
    aligned = data.annotations.reindex(samples)
    clinical = data.survival.loc[data.survival.index.isin(samples), ["Time", "Status"]]
    clinical = clinical.reindex(samples[samples.isin(clinical.index)]).dropna()

    annotation_columns = list(getattr(data, "subtype_fields", aligned.columns))
    annotation_columns = [column for column in annotation_columns if column in aligned]
    if data.cohort != "TCGA":
        annotations = (
            aligned.loc[:, annotation_columns]
            .drop(columns=["Time", "Status"], errors="ignore")
            .rename_axis("Samples")
        )
        return LegacyViews(
            annotations=annotations,
            clinical=clinical.rename_axis("sample"),
            cancer_type=None,
            heatmap_annotations=_heatmap_annotations(data.cohort, aligned, annotations),
        )

    if "Cancer Type" in aligned and "Cancer Type" not in annotation_columns:
        annotation_columns.insert(0, "Cancer Type")
    annotations = (
        aligned.loc[:, annotation_columns]
        .drop(columns=["bcr_patient_barcode", "Time", "Status"], errors="ignore")
        .rename_axis("bcr_patient_barcode")
    )
    molecular_sources = [column for column in aligned if column.startswith("Subtype_")]
    clinical_fields = aligned.drop(
        columns=[
            *annotation_columns,
            *molecular_sources,
            *TCGA_SOURCE_ENDPOINT_COLUMNS,
            "bcr_patient_barcode",
            "Time",
            "Status",
        ],
        errors="ignore",
    )
    clinical = clinical.join(clinical_fields, how="left")
    for field in TCGA_UNUSED_COX_FIELDS:
        if field not in clinical:
            clinical[field] = pd.NA

    cancer_types = (
        annotations.get("Cancer Type", pd.Series(dtype=str)).dropna().unique()
    )
    cancer_type = str(cancer_types[0]) if len(cancer_types) == 1 else "PanCancer"
    return LegacyViews(
        annotations=annotations,
        clinical=clinical.rename_axis("bcr_patient_barcode"),
        cancer_type=cancer_type,
        heatmap_annotations=_heatmap_annotations(data.cohort, aligned, annotations),
    )


@contextmanager
def _analysis_errors(label: str):
    """Keep import/runtime failures in the tab that requires the legacy module."""
    try:
        yield
    except (
        AttributeError,
        ImportError,
        IndexError,
        KeyError,
        OSError,
        RuntimeError,
        TypeError,
        ValueError,
    ) as error:
        st.error(f"{label} could not run. {error}")


def _gene_selection(
    tabs: dict[str, DeltaGenerator],
    data: CohortData,
    legacy_root: Path,
    paths: dict[str, str],
    gene_source: str,
    exports: dict[str, CsvResult],
    *, filters: dict | None = None,
) -> GeneSelection | None:
    if gene_source == "finder":
        from .gene_set_finder import render_gene_set_finder

        finder = tabs["Gene Set Finder"]
        with finder, st.container(key="finder-view"), _analysis_errors("Gene Set Finder"):
            return render_gene_set_finder(data, legacy_root, paths, exports, visible=finder.open, filters=filters)
        return None
    st.session_state.pop("_finder_applied", None)
    clear_gene_subset("finder-candidates")
    st.session_state.pop("_filtered_reference", None)
    if tabs["Gene Set Finder"].open:
        tabs["Gene Set Finder"].title("Gene Set Finder", anchor=False)
        tabs["Gene Set Finder"].info("Choose **Finder** under **Gene source** in the sidebar to select genes.")
    if gene_source == "manual" and st.session_state.get("_restored_genes"):
        from .session_genes import restored_selection

        return restored_selection(data, paths, exports, visible=tabs["Genes Handling"].open)
    return select_input(data, paths, exports, slot="demo" if gene_source == "demo" else "active",
                        visible=tabs["Genes Handling"].open)


def _initialize_r() -> None:
    from Scripts.rpy2_heatmap_plots import r_libraries

    r_libraries()


def _ssgsea_heatmap_inputs(paths: dict[str, str], sample_field: str) -> None:
    current_annotations = pd.read_csv(
        paths["annotations"], dtype=str, keep_default_na=False
    )
    index_field = current_annotations.columns[0]
    has_clusters = "Cluster" in current_annotations
    if not has_clusters:
        current_annotations.insert(1, "Cluster", "Samples")
    if not has_clusters or index_field != sample_field:
        current_annotations.rename(columns={index_field: sample_field}).to_csv(
            paths["annotations"], index=False
        )
    colors = Path(paths["annotation_colors"])
    if not colors.is_file():
        pd.DataFrame(columns=["column", "type", "color"]).to_csv(colors, index=False)


def _ssgsea_survival_variables(cohort, groups, survival, clinical, annotations):
    from Scripts.multivariate_analysis import sg_ssgsea_multi_data

    features, filtered, available = sg_ssgsea_multi_data(
        cohort, groups, survival, clinical, annotations
    )
    if cohort == "TCGA":
        # The reference selector skips the literal "nan" used by the legacy table.
        categorical = features.drop(columns=["Time", "Status"]).select_dtypes(
            include=["object", "string"]
        )
        features = features.assign(**categorical.fillna("nan"))
    return features, filtered, available


def _zscore_frame(expression: pd.DataFrame, *, axis: int, nan_policy: str) -> pd.DataFrame:
    from scipy.stats import zscore

    values = zscore(expression.to_numpy(), axis=axis, nan_policy=nan_policy)
    return pd.DataFrame(values, index=expression.index, columns=expression.columns)


def _discard_stale_clustering_outputs(
    results: ClusterResults, paths: dict[str, str], user_id: str, *, keep_prepared: bool = False,
) -> None:
    has_sample_clustering = results.samples is not None and not results.samples.empty
    directory = Path(paths["heatmap_png"]).parent
    obsolete = []
    if not has_sample_clustering:
        st.session_state.pop("_active_survival_report", None)
        st.session_state.pop("_clustering_heatmap_render", None)
        st.session_state.pop("_clustering_survival_render", None)
        st.session_state.pop("_correlation_plot_revision:samples", None)
        st.session_state.pop("_cluster_scatter_2d:sample", None)
        st.session_state.pop("_cluster_scatter_3d:sample", None)
        st.session_state.pop("_nmf_consensus_plot", None)
        obsolete.extend(
            Path(paths[key]) for key in (
                "heatmap_png", "heatmap_pdf", "survival_png", "survival_pdf",
                "sample_embedding", "sample_clusters", "cluster_survival",
                "sample_scatter_2d", "sample_scatter_3d", "nmf_consensus",
                "sample_correlation_colors", "annotation_colors",
            )
        )
        obsolete.append(directory / f"cluster_colors_{user_id}.csv")
        obsolete.extend(directory / f"{name}_{user_id}.txt" for name in ("dim_red_info", "clust_info"))
        obsolete.extend(directory / f"corr_hm_samples{user_id}.{fmt}" for fmt in ("png", "pdf"))
    if results.processed is None:
        if not keep_prepared:
            st.session_state.pop("_prepared_clustering", None)
            obsolete.extend(Path(paths[key]) for key in ("expression", "nmf_expression", "final_gene_list"))
        st.session_state.pop("_correlation_plot_revision:genes", None)
        st.session_state.pop("_cluster_scatter_2d:gene", None)
        st.session_state.pop("_cluster_scatter_3d:gene", None)
        obsolete.extend(
            Path(paths[key]) for key in (
                "annotations", "gene_clusters",
                "gene_embedding", "gene_scatter_2d", "gene_scatter_3d",
                "gene_correlation_colors",
            )
        )
        obsolete.extend(directory / f"{name}_{user_id}.txt" for name in ("dim_red_info_gene", "clust_info_gene"))
        obsolete.extend(directory / f"corr_hm_genes{user_id}.{fmt}" for fmt in ("png", "pdf"))
    if not has_sample_clustering or not Path(paths["survival_png"]).is_file():
        obsolete.extend(Path(paths[key]) for key in ("survival_summary", "survival_pairwise"))
    for path in obsolete:
        path.unlink(missing_ok=True)


def render_analysis_tabs(
    tabs: dict[str, DeltaGenerator], data: CohortData, legacy_root: Path, gene_source: str,
    *, filters: dict | None = None, report_workload=None,
) -> None:
    """Run gene selection and clustering on the globally filtered cohort."""
    from .session_artifacts import session_paths

    from .analysis_clustering import (
        ClusterResults,
        render_clustering,
        validate_uploaded_groups,
    )

    views = legacy_views(data)
    user_id, paths = session_paths()
    exports: dict[str, CsvResult] = {}
    genes_tab = tabs["Genes Handling"]
    source_names = {"demo": "NE50 demo", "manual": "Your gene list", "finder": "Gene Set Finder"}
    if gene_source == "manual" and (restored := st.session_state.get("_restored_genes")):
        origin = restored[0]["source"]
        source_names["manual"] = source_names.get(origin, "Your gene list")
    selection = None
    header = None
    with genes_tab, st.container(key="handling-input"), _analysis_errors("Genes Handling"):
        if genes_tab.open:
            header = st.container()
        selection = _gene_selection(tabs, data, legacy_root, paths, gene_source, exports, filters=filters)
        if genes_tab.open and gene_source == "finder" and selection is None:
            st.info("Choose genes in Gene Set Finder or switch to **My list** in the sidebar.")

    selected = selection.selected if selection is not None else None
    uploaded_groups = None
    if selected is not None and selection.groups is not None:
        with genes_tab, _analysis_errors("Uploaded gene groups"):
            uploaded_groups = validate_uploaded_groups(selection.groups.reset_index(), selected.index)
        if uploaded_groups is None:
            selected = None
            selection = None
    if report_workload is not None:
        if selected is not None:
            report_workload(data.expression.shape[1], selected.shape[0])
        elif selection is None and gene_source != "finder":
            # Invalid input already has a blocking notice. An empty but valid
            # manual list still has a GeneSelection, and Finder may be pending.
            report_workload()
    results = ClusterResults()
    if selected is None or selected.empty:
        clear_gene_subset()
        st.session_state.pop("_clustering_input", None)
        st.session_state.pop("_using_uploaded_gene_clusters", None)
    else:
        matrix_key = (user_id, data.cache_token, tuple(selected.index), tuple(selected.columns))
        groups_key = tuple(uploaded_groups) if uploaded_groups is not None else None
        previous = st.session_state.get("_clustering_input")
        if previous != (matrix_key, groups_key):
            _discard_stale_clustering_outputs(
                results, paths, user_id, keep_prepared=previous is not None and previous[0] == matrix_key,
            )
            st.session_state["_clustering_input"] = (matrix_key, groups_key)

    st.session_state.pop("_session_cluster_snapshot", None)
    st.session_state.pop("_assignment_versions", None)
    if selected is None or selected.empty or len(selected.columns) < 8:
        from .cluster_session import clear

        clear()
    with tabs["Clustering"], _analysis_errors("Clustering"):
        finder_enabled = gene_source == "finder"
        if selected is None or selected.empty:
            if finder_enabled:
                st.info("Apply a nonempty selection in Gene Set Finder or choose **My list** in the sidebar.")
            if tabs["Clustering"].open:
                render_clustering_welcome(demo_active=gene_source == "demo")
        elif len(selected.columns) < 8:
            st.warning("Clustering requires at least 8 samples.")
        else:
            if finder_enabled:
                st.caption(f"Gene Set Finder · {len(selected):,} chosen genes")
            results = render_clustering(
                data.cohort,
                user_id,
                paths,
                selected,
                views,
                uploaded_groups,
                exports,
                active=tabs["Clustering"].open,
                context={
                    "cohort": data.cohort, "endpoint": data.endpoint, "data_revision": data.cache_token or "unversioned",
                    "gene_source": source_names[gene_source], "filtered_samples": len(data.expression.columns),
                    "selected_genes": len(selected), **(filters or {}),
                },
            )

    _discard_stale_clustering_outputs(results, paths, user_id)
    with genes_tab, st.container(key="handling-view"), _analysis_errors("Gene processing summary"):
        render_overview(
            selection, results, data.expression.columns, exports, header=header,
            context=f"**{data.cohort}** · {len(data.expression.columns):,} samples · {source_names[gene_source]}",
        )
    if "Statistics" in tabs and (
        tabs["Statistics"].open or "_statistics_session" in st.session_state or "_statistics_cox" in st.session_state
    ):
        tab = tabs["Statistics"]
        with tab, st.container(key="statistics-view"), _analysis_errors("Statistics"):
            from .statistics import render_statistics

            render_statistics(data, results, exports, active=tab.open)

    if "ssGSEA" in tabs:
        from .ssgsea import render_ssgsea

        tab = tabs["ssGSEA"]
        with tab, st.container(key="ssgsea-view"), _analysis_errors("ssGSEA"):
            render_ssgsea(data, results, views, exports, active=tab.open)

    if "Single Gene" in tabs:
        from .gene_expression import render_gene_expression

        tab = tabs["Single Gene"]
        with tab, st.container(key="gene-view"), _analysis_errors("Single Gene"):
            render_gene_expression(data, views, results.samples, selected, exports, active=tab.open)

    if "Ontology" in tabs and (tabs["Ontology"].open or "_ontology_session" in st.session_state):
        tab = tabs["Ontology"]
        with tab, st.container(key="ontology-view"), _analysis_errors("Ontology"):
            from .ontology import render_ontology

            render_ontology(data, results, selected, exports, active=tab.open)

    followup_tabs = {"Gene Compare", "Gene Survival", "Multivariate & Chi²"}.issubset(tabs)
    if followup_tabs:
        _render_followup_analyses(tabs, data, views, user_id, paths, results)
    from .session_ui import render_session

    st.session_state["_export_samples"] = tuple(data.expression.columns)
    render_session(legacy_root, data, selection, gene_source, filters, exports.get("finder_settings.csv"))
    render_result_download(user_id, exports, include_legacy_files=followup_tabs, paths=paths)


def _render_followup_analyses(
    tabs: dict[str, DeltaGenerator],
    data: CohortData,
    views: LegacyViews,
    user_id: str,
    paths: dict[str, str],
    results: ClusterResults,
) -> None:
    from .legacy_chi_square import chi_square_callback
    from .legacy_r import legacy_r_fragment

    annotations = views.annotations
    samples = results.samples
    clinical = views.clinical.rename_axis("sample")

    with tabs["Gene Compare"], _analysis_errors("Gene Compare"):
        if st.toggle(":blue[Use ] :red[Gene Compare]", key="gc_chb"):
            if len(data.expression.columns) < 8:
                st.warning("Gene Compare requires at least 8 samples.")
            else:
                from Scripts.gene_compare import gene_comp

                st.fragment(_bind(gene_comp.__wrapped__, zscore=_zscore_frame))(
                    user_id,
                    data.expression,
                    annotations.copy(),
                    data.cohort,
                    annotations.copy(),
                    samples,
                )

    with tabs["Gene Survival"], _analysis_errors("Gene Survival"):
        if st.toggle(":blue[Use ] :red[Gene Survival]", key="remastered_gene_survival"):
            if len(data.expression.columns) < 8:
                st.warning("Gene Survival requires at least 8 selected samples.")
            else:
                from Scripts.single_gene import sg_analysis_surv

                _initialize_r()
                legacy_r_fragment(
                    sg_analysis_surv,
                    "surv_plot",
                    "multi_var",
                    sg_ssgsea_multi_data=_ssgsea_survival_variables,
                )(
                    user_id,
                    data.expression,
                    clinical.copy(),
                    data.cohort,
                    annotations.copy(),
                )

    with tabs["Multivariate & Chi²"], _analysis_errors("Multivariate & Chi²"):
        if st.toggle(
            ":blue[Use ] :red[Multivariate ] :blue[and ] :red[Chi Square Test]",
            key="chi_ch",
        ):
            if samples is None or samples.empty:
                st.info(
                    "Cluster the selected samples to start the multivariate and chi-square analyses."
                )
            else:
                from Scripts.multivariate_analysis import mv_db

                if not clinical.empty and results.processed is not None:
                    with _analysis_errors("Multivariate analysis"):
                        _initialize_r()
                        legacy_r_fragment(mv_db, "multi_var")(
                            samples.copy(),
                            results.processed,
                            paths["cox_input"],
                            user_id,
                            data.cohort,
                            paths["cox_summary"],
                            paths["forest_pdf"],
                            paths["forest_png"],
                            annotations.copy(),
                            views.clinical.copy(),
                        )
                else:
                    st.warning("Insufficient data available for Multivariate Analysis.")
                if (annotations.nunique(dropna=True) > 1).sum() >= 2:
                    chi_square_callback()(
                        samples.copy(),
                        annotations.copy(),
                        paths["contingency"],
                        paths["component_counts"],
                        paths["chi_heatmap"],
                        paths["chi_counts"],
                    )
                else:
                    st.info(
                        "The chi-square test requires at least two varying annotations for the current controls."
                    )

