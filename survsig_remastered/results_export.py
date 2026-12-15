"""On-demand Standard or Full CSV archives with optional session recovery."""

from collections.abc import Callable
from dataclasses import dataclass
from functools import partial
from hashlib import sha256
from io import BytesIO, TextIOWrapper
from pathlib import Path
from stat import S_ISREG
from typing import TYPE_CHECKING, BinaryIO
from zipfile import ZIP_DEFLATED, ZipFile

import streamlit as st

if TYPE_CHECKING:
    import pandas as pd

SURVSIG_DOI = "10.1016/j.csbj.2025.06.010"

_DESCRIPTIONS = {
    "files": "Index of the current result archive and SurvSig publication DOI.",
    "SurvSig_session": "Session file for restoring the selected cohort, filters, genes and group assignments.",
    "analysis_settings": "Applied gene processing, Finder, association and enrichment details by source and record.",
    "samples": "Filtered samples, heatmap tracks, sample groups, survival data and exclusion reasons.",
    "gene_samples": "Single Gene survival and comparison inputs with independent eligibility flags.",
    "statistics_contingency": "Observed and expected category counts and standardized residuals by sample group.",
    "clustering_settings": "Applied sample and gene settings, filters, seed and software versions.",
    "expression": "Gene expression matrix used in the heatmap, with the selected scaling.",
    "nmf_expression": "Nonnegative matrix prepared for NMF.",
    "annotations": "Sample annotations for the expression heatmap.",
    "sample_embedding": "Sample coordinates or input features when reduction is disabled.",
    "gene_embedding": "Gene coordinates or input features when reduction is disabled.",
    "sample_clusters": "Sample groups defined by clustering or the selected annotation.",
    "gene_clusters": "Gene labels used for the heatmap and downstream analyses.",
    "uploaded_gene_clusters": "Gene group assignments from the input list.",
    "cluster_colors": "Colors assigned to sample groups.",
    "annotation_colors": "Colors assigned to expression heatmap annotations.",
    "sample_correlation_colors": "Colors used on the sample correlation heatmap.",
    "gene_correlation_colors": "Colors used on the gene correlation heatmap.",
    "nmf_consensus": "Consensus matrix from repeated NMF clustering.",
    "cluster_survival": "Survival times, event indicators and sample groups.",
    "survival_summary": "Kaplan–Meier estimates by sample group.",
    "survival_pairwise": "Pairwise log-rank comparisons of sample groups.",
    "final_gene_list": "Genes retained after clustering preprocessing.",
    "gene_list": "Selected gene symbols before clustering exclusions.",
    "gene_mapping": "Input identifiers, resolved gene symbols and decisions.",
    "gene_processing": "Counts at each step of gene selection.",
    "gene_exclusions": "Entries omitted during mapping or clustering and the reason.",
    "gene_clusters_upload": "Active gene groups in Gene,Cluster format for re-upload.",
    "not_dataset_genes": "Recognized genes absent from this cohort.",
    "not_dictionary_genes": "Input identifiers that could not be resolved.",
    "corrected_genes": "Input names matched to a different gene symbol.",
    "ssgsea_scores": "Normalized enrichment scores (NES) for each sample and gene set.",
    "finder_ranking": "Gene Set Finder ranking in the reference cohort.",
    "finder_settings": "Applied gene selection and transfer parameters.",
    "finder_candidates_mapping": "Candidate identifiers mapped to the reference cohort.",
    "finder_samples": "Sample counts used in gene selection.",
    "finder_exclusions": "Genes outside the selected set and reasons for exclusion.",
    "finder_model_metrics": "Performance measures for the fitted clinical classifier.",
    "finder_confusion_matrix": "Observed versus predicted classes for the clinical classifier.",
    "statistics_overview": "Global associations, effect sizes and adjusted p-values by variable.",
    "statistics_table1": "Clinical characteristics and missing values by sample group.",
    "statistics_associations": "Selected variable, test settings and numbers of tests.",
    "statistics_pairwise": "Pairwise comparisons of sample groups for the selected variable.",
    "statistics_pairwise_p": "Matrix of raw pairwise p-values.",
    "statistics_pairwise_bh": "Matrix of BH-adjusted pairwise p-values.",
    "statistics_counts": "Observed counts by sample group and category.",
    "statistics_expected": "Expected counts under independence.",
    "statistics_residuals": "Standardized residuals by sample group and category.",
    "statistics_cox_estimates": "Hazard ratios and confidence intervals for model contrasts.",
    "statistics_cox_models": "Cox model summaries and minimum category size.",
    "statistics_cox_global_test": "Joint test of the sample group term.",
    "statistics_cox_samples": "Cox sample inclusion and reasons for exclusion.",
    "statistics_cox_ph_tests": "Tests of the proportional hazards assumption.",
    "statistics_cox_scaled_schoenfeld": "Scaled Schoenfeld residuals for Cox diagnostics.",
}

_ANALYSIS_TABLES = {
    "groups": "Survival groups and analysis eligibility for each sample.",
    "threshold_scan": "Candidate cutoffs evaluated for survival grouping.",
    "cox": "Multivariable Cox model estimates.",
    "survival_summary": "Kaplan–Meier estimates by survival group.",
    "pairwise": "Pairwise log-rank comparisons of survival groups.",
    "compare_pair": "Correlation and sample count for the selected pair.",
    "compare_samples": "Individual values and exclusions for the selected pair.",
    "compare_scan": "Correlation ranking and BH-adjusted p-values.",
    "compare_groups_x": "Group comparisons for the X axis.",
    "compare_groups_y": "Group comparisons for the Y axis.",
    "compare_groups": "Group comparisons by axis, with separate adjustment for each axis.",
}


def _file_index(filenames, paths):
    import pandas as pd

    roles = {Path(path).name: key for key, path in paths.items()}
    rows = []
    for filename in sorted(filenames):
        role = roles.get(filename, Path(filename).stem)
        description = _DESCRIPTIONS.get(role)
        if filename == "ssgsea/ssgsea_scores.csv":
            description = "Wide NES scores and available survival and comparison data with separate eligibility flags."
        elif filename == "statistics/statistics_cox_models.csv":
            description = "Cox model summaries and the global sample group test where applicable."
        if not description and role.startswith(("gene_", "ssgsea_")):
            description = _ANALYSIS_TABLES.get(role.partition("_")[2])
        if role.startswith("ontology_"):
            description = {
                "mapping": "Query genes and their reference mapping.",
                "terms": "Enrichment tests, overlaps, adjusted p-values and filter status.",
                "settings": "Reference release, background, sizes and correction method.",
            }.get(role.rsplit("_", 1)[-1])
        if not description:
            description = role.replace("_", " ").replace("ssgsea", "ssGSEA").replace("cox", "Cox")
        rows.append((filename, description, SURVSIG_DOI))
    return CsvResult(pd.DataFrame(rows, columns=["File", "Description", "DOI"]), index=False)


@dataclass(frozen=True)
class CsvResult:
    table: "pd.DataFrame | pd.Series"
    index: bool = True
    header: bool = True


@dataclass(frozen=True)
class DeferredCsvResult:
    """Keep immutable inputs only. A download may execute outside the Streamlit session."""

    factory: Callable[[], "pd.DataFrame | pd.Series"]
    index: bool = True
    header: bool = True

    @property
    def table(self):
        return self.factory()


_FILES_CHANGED = "The result files changed. Download the latest results again."


@dataclass(frozen=True)
class _LegacyCsv:
    path: Path
    revision: tuple[int, ...]
    digest: bytes


def _stream_legacy_csv(path: Path, member: BinaryIO | None = None) -> bytes:
    """Hash the exact chunks sent to the ZIP, even if a writer later restores the original file."""
    digest = sha256()
    try:
        with path.open("rb") as source:
            while chunk := source.read(1024 * 1024):
                digest.update(chunk)
                if member is not None:
                    member.write(chunk)
    except (FileNotFoundError, IsADirectoryError, NotADirectoryError) as error:
        raise RuntimeError(_FILES_CHANGED) from error
    return digest.digest()


def _result_manifest(directory: Path) -> tuple[_LegacyCsv, ...]:
    if not directory.is_dir():
        return ()
    files = []
    for path in sorted(directory.iterdir()):
        if path.name.startswith(".") or path.suffix.casefold() != ".csv":
            continue
        try:
            info = path.lstat()
        except FileNotFoundError:
            continue
        if S_ISREG(info.st_mode) and info.st_size > 0:
            identity = info.st_dev, info.st_ino, info.st_size, info.st_mtime_ns, info.st_ctime_ns
            files.append(_LegacyCsv(path, identity, _stream_legacy_csv(path)))
    return tuple(files)


def build_result_zip(
    directory: Path | None, *, manifest: tuple | None = None,
    tables: dict[str, CsvResult] | None = None,
    paths: dict[str, str] | None = None,
    standard: bool = False, modules: tuple[str, ...] | None = None, samples: tuple = (),
    expression: bool = False, session_file: Callable[[], bytes] | None = None,
) -> bytes:
    """Write result tables to the ZIP in chunks, without an intermediate CSV file."""
    current = _result_manifest(directory) if directory is not None else ()
    if manifest is not None and current != manifest:
        raise RuntimeError(_FILES_CHANGED)
    sources = {item.path.name: item for item in current}
    if tables:
        if standard or modules is not None:
            from .export_tables import section, standard_tables, table_roles

            roles = table_roles(tables, paths or {})
            selected = {path: role for path, role in roles.items() if modules is None or section(role) in modules}
            if standard:
                # Only internally defined role names can become Standard ZIP member paths.
                logical = {role: tables[path] for path, role in selected.items()}
                sources.update(standard_tables(logical, samples, expression))
            else:
                sources.update((Path(path).name, tables[path]) for path in selected)
        else:
            sources.update((Path(path).name, table) for path, table in tables.items())
    if session_file is not None:
        from .session_file import SESSION_FILE

        sources[SESSION_FILE] = session_file()
    if paths is not None and sources:
        sources["files.csv"] = _file_index(set(sources) | {"files.csv"}, {} if standard else paths)
    result = BytesIO()
    # Level 3 substantially reduces the cost of large numeric CSVs versus the default.
    with ZipFile(result, "w", compression=ZIP_DEFLATED, compresslevel=3) as archive:
        try:
            for name, source in sorted(sources.items()):
                if isinstance(source, _LegacyCsv):
                    with archive.open(name, "w", force_zip64=True) as member:
                        if _stream_legacy_csv(source.path, member) != source.digest:
                            raise RuntimeError(_FILES_CHANGED)
                elif isinstance(source, bytes):
                    archive.writestr(name, source)
                else:
                    with archive.open(name, "w", force_zip64=True) as member:
                        with TextIOWrapper(member, encoding="utf-8", newline="") as csv:
                            source.table.to_csv(csv, index=source.index, header=source.header)
        except FileNotFoundError as error:
            raise RuntimeError(_FILES_CHANGED) from error
    if directory is not None and current != _result_manifest(directory):
        raise RuntimeError(_FILES_CHANGED)
    return result.getvalue()


def render_result_download(
    user_id: str, tables: dict[str, CsvResult], *, include_legacy_files: bool = False,
    paths: dict[str, str] | None = None,
) -> None:
    """Register a download without creating an archive during a page rerun."""
    if paths and tables and not include_legacy_files:
        with st.sidebar:
            _export_options(user_id, tables, paths)
        return
    directory = (
        (Path("result_data") / f"result_data_{user_id}").resolve() if include_legacy_files else None
    )
    _register_download(_panel(st.sidebar), user_id, tables, paths, directory=directory)


def _panel(sidebar):
    panel = sidebar.expander("Export results", icon=":material/download:")
    sidebar.caption("Results and settings · ZIP")
    return panel


@st.fragment
def _export_options(user_id, tables, paths):
    """Editing a ZIP selection should not reload the cohort or rerender the plots."""
    from .export_tables import BASE, SECTIONS, section, table_roles
    from .session_ui import session_download

    panel = _panel(st)
    mode = panel.segmented_control("Export format", ["Standard", "Full"], required=True,
                                   default="Standard", key="export_format", width="stretch",
                                   label_visibility="collapsed")
    standard = mode == "Standard"
    panel.caption("Combined tables in folders. Choose which results to include." if standard else
                  "Original CSV files, including available matrices, scans and diagnostics.")
    roles = table_roles(tables, paths)
    available = {section(role) for role in roles.values()}
    modules = tuple(name for name, key in SECTIONS.items() if name in available and
                    panel.checkbox(name, value=True, key=f"export_section_{key}"))
    expression = False
    if standard and BASE in modules and "expression" in roles.values():
        expression = panel.checkbox("Include expression matrix", key="export_expression",
                                    help="Uses the heatmap scaling. Large cohorts may take longer to export.")
    snapshot = session_download()
    if snapshot is not None and not panel.checkbox(
        "Include session file", value=True, key="export_session",
        help="Includes gene and sample IDs and group assignments even when a result section is unchecked.",
    ):
        snapshot = None
    _register_download(panel, user_id, tables, paths, standard=standard, modules=modules,
                       expression=expression, session_file=snapshot)


def _register_download(panel, user_id, tables, paths, *, directory=None, standard=False,
                       modules=None, expression=False, session_file=None):
    from .export_tables import BASE

    filename = panel.text_input(
        "Name of results package", value="My_Results", max_chars=100
    ).strip()
    if not filename:
        filename = "My_Results"
    if not filename.lower().endswith(".zip"):
        filename += ".zip"
    manifest = _result_manifest(directory) if directory is not None else ()
    samples = st.session_state.get("_export_samples", ()) if standard else ()
    enabled = bool(tables or manifest) and modules != ()
    download = partial(build_result_zip, directory, manifest=manifest, tables=tables.copy(), paths=paths,
                       standard=standard, modules=modules, expression=expression, samples=samples,
                       session_file=session_file)
    panel.download_button(
        "Download Results",
        data=download if enabled else b"",
        file_name=filename,
        mime="application/zip",
        on_click="ignore",
        disabled=not enabled,
        key=f"dwnld_btn_{user_id}",
    )
    if paths is not None:
        if modules == ():
            panel.caption("Select at least one result section to download a ZIP.")
        elif tables:
            panel.caption("See files.csv for a guide to this ZIP." + (
                " See clustering_settings.csv for applied settings."
                if "clustering_settings.csv" in tables and (modules is None or BASE in modules) else ""
            ))
        panel.caption(f"Cite SurvSig · [Nemes et al. (2025)](https://doi.org/{SURVSIG_DOI})")
