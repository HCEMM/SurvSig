"""An applied Finder run has a single lifetime across the UI, handoff and CSV downloads."""

from __future__ import annotations

from dataclasses import dataclass, replace
from functools import partial
from json import dumps
from pathlib import Path
from pickle import loads
from uuid import uuid4

import pandas as pd

from .finder_core import (
    BINNED,
    KRUSKAL,
    MAD,
    MANN,
    SD,
    FinderOptions,
    FinderResult,
    fingerprint,
)
from .gene_input import GeneSelection
from .gene_mapping import MappingResult, exact_finder_result
from .gene_subset import cached_gene_subset
from .large_data import check_gene_count, gene_limit
from .results_export import CsvResult, DeferredCsvResult


def scope_options(options):
    """Only compatible edits can leave the prior gene list applied while editing."""
    return (
        options.method, options.legacy, options.field, options.groups,
        options.percentile is not None, options.variance_source, options.top, options.balance,
        options.balance_top, options.balance_components, options.representative,
        options.distance, options.keep_genes,
    )


def label_key(source, field):
    if not field:
        return None
    if field in source.annotations:
        labels = source.annotations[field]
    elif field == f"{source.endpoint} Status (event)":
        labels = source.survival.Status
    else:
        return None
    return fingerprint(field, tuple(labels.index), tuple(labels.astype("string").fillna("")))


def _settings(options, source, active, result, run_id, candidates, reference_filters):
    settings = {
        "Run": run_id, "Version": "finder-v1", "Reference": source.cohort,
        "Reference filters": dumps(reference_filters or {}, ensure_ascii=False),
        "Reference samples": source.expression.shape[1], "Ranking samples": len(result.samples),
        "Eligible input rows": len(source.expression), "Active cohort": active.cohort,
        "Active samples": active.expression.shape[1], "Transferred": len(result.genes),
        "Transfer limit": gene_limit(active.expression.shape[1]),
        "Candidates": "Custom list" if candidates is not None else "All measured",
        "Method": options.method, "Missing expression": "Legacy complete samples" if options.legacy else "Preserve samples",
        "Requested K": options.count if options.count is not None else "Automatic",
        "Reference revision": source.cache_token or "unversioned",
        "Active revision": active.cache_token or "unversioned",
    }
    if options.clinical:
        settings.update({"Clinical detail": options.field, "Groups": " | ".join(options.groups),
                         "Balance groups": options.balance})
        if options.balance:
            settings.update({"Balance top": options.balance_top, "Balance PCA": options.balance_components or "Off",
                             "Representative": options.representative, "Distance": options.distance,
                             "Reduce genes to": options.keep_genes or "Off"})
            if options.balance_components:
                settings["Random state"] = options.seed
        if options.method in (KRUSKAL, MANN):
            settings.update({"Top variable": options.top or "All", "Correction": options.correction,
                             "Alpha": options.alpha, "Direction": options.direction})
        elif options.f_ranking:
            settings.update({"Random state": options.seed, "Holdout fraction": 0.2,
                             "Gene ranking": options.f_ranking,
                             "Uniform bins": 10 if options.f_ranking == BINNED else "Off"})
            if options.classifier:
                settings["Classifier"] = options.classifier
    elif options.method not in (SD, MAD):
        settings.update({"Components": options.components, "Random state": options.seed,
                         "Ranking": options.ranking, "Variance percentile": options.percentile or "Off",
                         "Variance source": options.variance_source if options.percentile else "Off"})
    return pd.DataFrame([{**settings, **result.details}])


def model_exports(metrics, matrix):
    return {
        "finder_model_metrics.csv": CsvResult(metrics, index=False),
        "finder_confusion_matrix.csv": CsvResult(matrix, index=True),
    }


def _excluded(ranking):
    table = ranking.table
    return table.loc[~table.Selected]


@dataclass(frozen=True)
class AppliedFinder:
    identity: str
    source_key: bytes
    target_key: bytes
    basis: str
    revision: str | None
    labels: bytes | None
    candidate_key: bytes | None
    options: FinderOptions
    edits: dict
    result: FinderResult
    settings: pd.DataFrame
    mapping: MappingResult
    candidates: pd.DataFrame | None
    compact: bool = False
    model_result: tuple[pd.DataFrame, pd.DataFrame] | None = None
    packed_ranking: bytes | None = None
    has_exclusions: bool = False

    def handoff_only(self):
        """Retain the applied list, never a partial or out-of-date ranking."""
        # Keep the clinical ranking axis for the overlap check on later sidebar changes.
        samples = self.result.samples if self.options.clinical else pd.Index([])
        minimal = FinderResult(pd.DataFrame(), self.result.genes, samples)
        return replace(self, compact=True, result=minimal, candidates=None, model_result=None,
                       packed_ranking=None, has_exclusions=False)

    def handoff(self, active, paths):
        genes = self.result.genes
        if genes.empty:
            return None
        selected = cached_gene_subset(
            active.expression, genes, token=active.cache_token, complete=False,
            directory=Path(paths["uploaded_gene_clusters"]).parent,
        )
        return None if selected.empty else GeneSelection(self.mapping, selected)

    def exports(self, active=None, selection=None):
        table = self.result.table
        settings = self.settings
        genes = self.result.genes
        if active is not None:
            genes = selection.selected.index if selection is not None else pd.Index([])
            settings = settings.assign(**{
                "Current active samples": active.expression.shape[1],
                "Current transfer limit": gene_limit(active.expression.shape[1]),
                "Current transferred": len(genes),
            })
            if self.options.clinical and self.basis == active.cohort:
                # Only expose the count. The ranking and analysis samples can be disjoint.
                overlap = self.result.samples.isin(selection.selected.columns).sum() if selection is not None else 0
                settings["Overlapping ranking samples"] = int(overlap)
        files = {"finder_settings.csv": CsvResult(settings, index=False)}
        if not genes.empty:
            files["gene_list.csv"] = CsvResult(genes.to_series(), index=False, header=False)
        if self.compact:
            return files
        ranking = (DeferredCsvResult(partial(loads, self.packed_ranking), index=False)
                   if self.packed_ranking is not None else CsvResult(table, index=False))
        files["finder_ranking.csv"] = ranking
        files["finder_samples.csv"] = CsvResult(self.result.counts, index=False)
        if self.model_result is not None:
            files.update(model_exports(*self.model_result))
        if self.candidates is not None:
            files["finder_candidates_mapping.csv"] = CsvResult(self.candidates, index=False)
        if self.has_exclusions:
            files["finder_exclusions.csv"] = DeferredCsvResult(partial(_excluded, ranking), index=False)
        return files


def apply_finder(source, active, options, cache, source_key, target_key, *, labels=None,
                 candidate_key=None, candidates=None, edits=None, reference_filters=None):
    """Calculate once and project onto the active matrix without storing an expression copy."""
    from .finder_expression import expression_result, project_result

    active_samples = active.expression.shape[1]
    if options.count is not None:
        check_gene_count(active_samples, options.count)
    model_result = None
    if options.clinical:
        from .finder_stats import clinical_result, evaluate_model
        reference = clinical_result(source, options, cache, source_key, max_genes=gene_limit(active_samples))
        if options.classifier:
            try:
                model_result = evaluate_model(
                    source, options, cache, source_key, options.classifier, selected=reference,
                )
            except (ArithmeticError, RuntimeError, ValueError) as error:
                status = f"{options.classifier} evaluation unavailable. {error}"
                reference = replace(reference, warnings=(*reference.warnings, status + " The gene ranking is retained."))
            else:
                status = "Evaluated"
                if options.balance:
                    notice = ("Groups were balanced before splitting. Model metrics describe this subset only "
                              "and may overestimate performance on new samples.")
                    reference = replace(reference, warnings=(*reference.warnings, notice))
            reference = replace(reference, details={**reference.details, "Model status": status})
    else:
        reference = expression_result(source, options, cache, source_key, max_genes=gene_limit(active_samples))
    result = project_result(reference, active, options, cache, target_key)
    check_gene_count(active_samples, len(result.genes))
    if not result.genes.is_unique:
        raise ValueError("Choose distinct genes for transfer.")
    identity = uuid4().hex
    return AppliedFinder(
        identity, source_key, target_key, source.cohort, source.cache_token, labels,
        candidate_key, options, edits or {}, result,
        _settings(options, source, active, result, identity, candidates, reference_filters),
        exact_finder_result(result.genes, active.expression.index), candidates, model_result=model_result,
        has_exclusions=not result.table.Selected.all(),
    )
