"""Group current result tables and compact them only on a Standard ZIP request."""

from __future__ import annotations

from pathlib import Path

import pandas as pd

from .results_export import CsvResult

BASE = "Gene list & clustering"
SECTIONS = {
    BASE: "clustering", "Statistics": "statistics", "ssGSEA": "ssgsea",
    "Single Gene": "single_gene", "Ontology": "ontology", "Gene Set Finder": "finder",
}
_GENES = {"gene_list", "gene_mapping", "gene_processing", "gene_exclusions", "gene_clusters_upload",
          "gene_clusters", "gene_embedding", "gene_correlation_colors"}
_PREFIXES = {"gene": "Single Gene", "statistics": "Statistics", "ssgsea": "ssGSEA",
             "ontology": "Ontology", "finder": "Gene Set Finder"}


def section(role: str) -> str:
    if role in _GENES:
        return BASE
    return _PREFIXES.get(role.partition("_")[0], BASE)


def table_roles(tables, paths):
    """Translate legacy filenames, never interpreting the run UUID as a variable."""
    names = {Path(path).name: key for key, path in paths.items()}
    return {path: names.get(Path(path).name, Path(path).stem) for path in tables}


def _sample_index(samples, frames):
    """Use cohort order. Never drop a sample because an analysis omitted it."""
    index = pd.Index(samples, name="Sample")
    if not index.is_unique:
        raise ValueError("The export requires unique cohort sample identifiers.")
    for frame in frames:
        if not frame.index.is_unique:
            raise ValueError("The export requires one row per sample in each analysis.")
        if len(samples) and not frame.index.isin(index).all():
            raise ValueError("Result samples changed. Download the latest results again.")
        if not len(samples):
            index = index.union(frame.index, sort=False)
    return index.rename("Sample")


def _cluster_samples(frames, samples):
    rows = {key: frames[key] for key in ("annotations", "sample_clusters", "cluster_survival") if key in frames}
    omitted = {}
    if "gene_exclusions" in frames:
        exclusions = frames["gene_exclusions"]
        missing = exclusions[exclusions.Stage == "Sample"]
        omitted = dict(zip(missing.Entry, missing.Reason))
    if not rows and not omitted:
        return None
    exclusions = pd.Series(omitted, dtype=object)
    index = _sample_index(samples, [*rows.values(), exclusions])
    out = pd.DataFrame(index=index)
    annotation = None
    if "clustering_settings" in frames:
        settings = frames["clustering_settings"]
        sample = settings.loc[settings.Section == "Sample clustering"].set_index("Parameter").Value
        annotation = sample.get("annotation")
        if annotation:
            out["Grouped by"] = annotation
        run = settings.loc[settings.Section == "Run"].set_index("Parameter").Value
        for field in ("cohort", "endpoint"):
            if field in run:
                out[field.capitalize()] = run[field]
    for key in ("sample_clusters", "annotations", "cluster_survival"):
        if key in rows and "Cluster" in rows[key]:
            out["Cluster"] = rows[key]["Cluster"]
            break
    assigned = out["Cluster"].notna() if "Cluster" in out else pd.Series(False, index=index)
    out["In clustering"] = assigned
    out["Clustering exclusion"] = exclusions.reindex(index).fillna(
        "No sample cluster assigned" if "sample_clusters" in rows else "No sample clustering result"
    ).mask(assigned, "")
    if "cluster_survival" in rows:
        from .cluster_survival import normalize_survival_rows

        survival = rows["cluster_survival"]
        out[["Time", "Status"]] = survival[["Time", "Status"]]
        try:
            valid = normalize_survival_rows(survival).index
        except ValueError:
            valid = ()
        out["Survival eligible"] = assigned & index.astype("string").isin(valid)
        out["Survival exclusion"] = out["Clustering exclusion"].mask(
            assigned & ~out["Survival eligible"], "Missing or invalid survival time or status")
        if annotation:
            from .sample_grouping import MISSING_GROUP

            out.loc[out["Cluster"] == MISSING_GROUP, "Survival exclusion"] = f"Missing annotation: {annotation}"
    if "annotations" in rows:
        tracks = rows["annotations"].drop(columns="Cluster", errors="ignore")
        out = out.join(tracks.add_prefix("Annotation "), how="left", validate="one_to_one")
    if annotation and "Cluster" in out and f"Annotation {annotation}" not in out:
        # The split replaces this track in the heatmap. Keep its named column in the CSV.
        out[f"Annotation {annotation}"] = out["Cluster"]
    return CsvResult(out)


def _gene_mapping(frames):
    report = frames["gene_mapping"].copy(deep=False)
    for role, name in (("gene_list", "Selected order"), ("final_gene_list", "Clustering order")):
        if role in frames and "Symbol" in report:
            order = {symbol: i for i, symbol in enumerate(frames[role], 1)}
            report[name] = report.Symbol.map(order).where(report.Status == "Selected").astype("Int64")
    return CsvResult(report, index=False)


def _analysis_samples(frames, prefix, samples):
    """Keep distinct group, endpoint and pair inclusion flags even for different scopes."""
    blocks = {}
    for key, label in (("scores", "NES"), ("groups", "Survival"), ("compare_samples", "Compare")):
        frame = frames.get(f"{prefix}_{key}")
        if frame is not None:
            blocks[label] = frame
    if not blocks:
        return None
    index = _sample_index(samples, blocks.values())
    out = pd.DataFrame(index=index)
    for name, frame in blocks.items():
        out[f"In {name} table"] = index.isin(frame.index)
        out = out.join(frame.add_prefix(f"{name} "), how="left", validate="one_to_one")
    return CsvResult(out)


def _contingency(frames):
    counts = frames["statistics_counts"]
    context = frames.get("statistics_associations")
    result = pd.DataFrame({
        "Variable": context.Variable.iat[0] if context is not None else "",
        "Cluster": counts.index.repeat(len(counts.columns)),
        "Category": counts.columns.tolist() * len(counts.index),
        "Observed": counts.to_numpy().ravel(),
    })
    for key, name in (("statistics_expected", "Expected"), ("statistics_residuals", "Standardized residual")):
        if key in frames:
            result[name] = frames[key].reindex_like(counts).to_numpy().ravel()
    return CsvResult(result, index=False)


def _settings(frames):
    """Keep each settings row identifiable, e.g. one record per ontology group."""
    records = []
    for role, table in sorted(frames.items()):
        if role in ("gene_processing", "finder_samples"):
            for i, entry in enumerate(table.itertuples(index=False), 1):
                records.append((role, i, getattr(entry, "Group", ""), entry.Stage, entry.Count))
        elif role in ("finder_settings", "statistics_associations") or (
                role.startswith("ontology_") and role.endswith("_settings")):
            for i, row in enumerate(table.to_dict("records"), 1):
                records.extend((role, i, row.get("Cluster", ""), key, value) for key, value in row.items())
    if records:
        return CsvResult(pd.DataFrame(records, columns=["Source", "Record", "Group", "Parameter", "Value"]),
                         index=False)
    return None


def standard_tables(tables: dict[str, CsvResult], samples: tuple, expression: bool) -> dict[str, CsvResult]:
    """Build analysis-specific tables without mutating any session or individual download."""
    # Forward individual CSVs unchanged. In particular do not materialize Full-only
    # matrices, excluded genes or long term lists while preparing combined tables.
    frames = {role: item.table for role, item in tables.items()
              if role not in {"nmf_expression", "finder_exclusions", "finder_ranking"}
              and (not role.startswith("ontology_") or role.endswith("_settings"))}
    output = {}
    settings = _settings(frames)
    if settings is not None:
        output["analysis_settings.csv"] = settings
    if "gene_list" in tables:
        output["genes/gene_list.csv"] = tables["gene_list"]
    if "gene_mapping" in tables:
        output["genes/gene_mapping.csv"] = _gene_mapping(frames)
    if "gene_clusters_upload" in tables:
        output["genes/gene_clusters.csv"] = tables["gene_clusters_upload"]
    elif "gene_clusters" in tables and "Samples" in frames["gene_clusters"]:
        # A disabled run emits a synthetic "Names,Cluster" table for the heatmap.
        output["genes/gene_clusters.csv"] = CsvResult(
            frames["gene_clusters"].rename(columns={"Samples": "Gene"}), index=False)
    cluster_samples = _cluster_samples(frames, samples)
    if cluster_samples is not None:
        output["clustering/samples.csv"] = cluster_samples
    if expression and "expression" in tables:
        output["clustering/expression.csv"] = tables["expression"]
    for key in ("clustering_settings", "survival_summary", "survival_pairwise"):
        if key in frames:
            output[f"clustering/{key}.csv"] = CsvResult(frames[key], index=False)

    for role, item in tables.items():
        if role in ("finder_ranking", "finder_candidates_mapping", "finder_model_metrics", "finder_confusion_matrix",
                    "statistics_overview", "statistics_table1", "statistics_pairwise", "statistics_cox_estimates",
                    "statistics_cox_samples", "statistics_cox_ph_tests") or (
                    role.startswith("ontology_") and role.endswith(("_mapping", "_terms"))):
            output[f"{SECTIONS[section(role)]}/{role}.csv"] = item
    if "statistics_counts" in frames:
        output["statistics/statistics_contingency.csv"] = _contingency(frames)
    if "statistics_cox_models" in frames:
        models = frames["statistics_cox_models"]
        if "statistics_cox_global_test" in frames:
            test = frames["statistics_cox_global_test"]
            columns = ["Model", *(name for name in test if name not in models)]
            models = models.merge(test[columns], on="Model", how="left", validate="one_to_one")
        output["statistics/statistics_cox_models.csv"] = CsvResult(models, index=False)

    for prefix, folder, name in (("gene", "single_gene", "gene_samples"), ("ssgsea", "ssgsea", "ssgsea_scores")):
        combined = _analysis_samples(frames, prefix, samples)
        if combined is not None:
            output[f"{folder}/{name}.csv"] = combined
        for key in ("survival_summary", "pairwise", "cox", "compare_pair", "compare_scan"):
            role = f"{prefix}_{key}"
            if role in tables:
                output[f"{folder}/{role}.csv"] = tables[role]
        groups = [frames[key] for key in (f"{prefix}_compare_groups_x", f"{prefix}_compare_groups_y")
                  if key in frames]
        if groups:
            output[f"{folder}/{prefix}_compare_groups.csv"] = CsvResult(
                pd.concat(groups, ignore_index=True), index=False)
    return output
