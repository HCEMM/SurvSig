"""Portable cohort settings and preflight checks for a minimal session."""

import re
from dataclasses import dataclass, replace
from hashlib import sha256
from pathlib import Path

import numpy as np
import pandas as pd

from . import selection
from .cohort import CohortData, subtype_options, subtype_samples
from .gene_subset import expression_values
from .large_data import check_gene_count, check_saved_count
from .lung import LUNG_COHORTS
from .session_file import _canonical


@dataclass(frozen=True)
class Preview:
    document: dict
    revision: str | None
    samples: int
    measured: int
    matches: bool


def check_selection_size(sample_count: int, gene_count: int) -> None:
    """Use the current global filters, before missing values or clustering remove rows."""
    check_saved_count(sample_count)
    check_gene_count(sample_count, gene_count)


def _check_annotation(data, samples, measured, axis, matches):
    """Rebuild the same filtered annotation view without copying the expression matrix."""
    from .analysis_tabs import legacy_views
    from .sample_grouping import annotation_groups

    metadata = replace(data, expression=data.expression.iloc[:0]).for_samples(samples)
    annotations = legacy_views(metadata).heatmap_annotations.loc[samples[measured]]
    groups = annotation_groups(annotations, axis["settings"]["annotation"])
    if matches and axis["assignments"]:
        current = {str(sample): str(group) for sample, group in groups.items()}
        if dict(axis["assignments"]) != current:
            raise ValueError("Saved sample groups disagree with the selected annotation.")


def _fingerprint(data: CohortData, samples, genes, clusters=None, expected_hash=None):
    """Hash only the inputs used here, not a local cache path or the entire TCGA matrix.

    Stream bounded expression blocks. Even for a noncontiguous subtype selection
    the preview never materializes a filtered copy of the full cohort.
    """
    digest = sha256(_canonical([list(samples), list(genes), data.endpoint]))
    for frame in (data.annotations.loc[samples], data.survival.reindex(samples)):
        digest.update(_canonical(list(frame.columns)))
        digest.update(pd.util.hash_pandas_object(frame, index=False).to_numpy(dtype="<u8").tobytes())
    rows = data.expression.index.get_indexer(genes)
    if (rows < 0).any():
        raise ValueError("Selected genes are missing from the cohort.")
    cols = data.expression.columns.get_indexer(samples)
    # Do not let pandas consolidate mixed dtypes across the full cohort.
    dtypes = data.expression.dtypes
    matrix = (data.expression.to_numpy(copy=False)
              if dtypes.nunique() == 1 and getattr(dtypes.iloc[0], "kind", "") in ("f", "i", "u") else None)
    batch = max(1, (4 * 1024**2) // (8 * len(cols)))
    measured_samples = np.zeros(len(cols), dtype=bool)
    measured_genes = np.zeros(len(rows), dtype=bool)
    eligible = np.zeros(len(rows), dtype=bool)
    variable = clusters is not None and (clusters["z_clustering"] or clusters["z_heatmap"])

    def eligibility(block, finite):
        complete = finite.all(axis=1)
        if variable:
            complete &= block.max(axis=1) != block.min(axis=1)
        return complete

    def values(start):
        ids = rows[start:start + batch]
        block = (expression_values(data.expression.iloc[ids, cols]) if matrix is None
                 else matrix[np.ix_(ids, cols)])
        return np.asarray(block, dtype="<f8", order="C")

    for start in range(0, len(rows), batch):
        block = values(start)
        finite = np.isfinite(block)
        measured_samples |= finite.any(axis=0)
        measured_genes[start:start + batch] = finite.any(axis=1)
        if clusters is not None:
            eligible[start:start + batch] = eligibility(block, finite)
        # Normalize NaN payload bits across machines, retaining signed infinities.
        if not finite.all():
            block = block.copy()
            block[np.isnan(block)] = np.nan
        digest.update(block)
    fingerprint = digest.hexdigest()
    if clusters is not None and measured_samples.any() and "annotation" in clusters["samples"]["settings"]:
        _check_annotation(data, samples, measured_samples, clusters["samples"], fingerprint == expected_hash)
    if clusters is not None and measured_samples.any() and fingerprint == expected_hash:
        expected = [s for s, keep in zip(samples, measured_samples) if keep]
        if expected != clusters["samples"]["ids"]:
            raise ValueError("The saved clustering has a different sample order.")
        # The selected list can contain genes omitted by clustering. Enforce
        # the same eligibility mask as clustering_preprocess before pinning labels.
        # A second pass is only necessary if selection discarded whole samples.
        if not measured_samples.all():
            for start in range(0, len(rows), batch):
                block = values(start)[:, measured_samples]
                eligible[start:start + batch] = eligibility(block, np.isfinite(block))
        if [genes[i] for i in np.flatnonzero(eligible)] != clusters["genes"]["ids"]:
            raise ValueError("The saved clustering has a different gene order.")
    return fingerprint, int(measured_genes.sum())


def capture_cohort(data, filters, requested, genes):
    """Freeze launch settings only. The contents are checked when the file is downloaded."""
    check_selection_size(len(data.expression.columns), len(genes))
    tcga = data.cohort == "TCGA"
    digest, _ = _fingerprint(data, data.expression.columns, genes)
    return {
        "collection": "TCGA" if tcga else selection.LUNG_COLLECTION,
        "dataset": data.cohort, "endpoint": data.endpoint,
        "cancer_type": requested if tcga else None,
        "tumor_types": list(filters.get("tumor_types", ())),
        "exclude": bool(filters.get("exclude_LC") or filters.get("exclude_NTL")),
        "combine_fields": filters.get("combine_fields", "OR"),
        "subtypes": {key.removeprefix("filter: "): list(values)
                     for key, values in filters.items() if key.startswith("filter: ")},
        "sample_count": len(data.expression.columns), "data_sha256": digest,
    }


def validate_cohort(saved):
    if not isinstance(saved, dict) or set(saved) != {
        "collection", "dataset", "endpoint", "cancer_type", "tumor_types", "exclude",
        "combine_fields", "subtypes", "sample_count", "data_sha256",
    }:
        raise ValueError("Invalid cohort settings.")
    name = saved["dataset"]
    tumors, requested = saved["tumor_types"], saved["cancer_type"]
    if (type(saved["exclude"]) is not bool or type(saved["sample_count"]) is not int
            or saved["sample_count"] < 1 or saved["combine_fields"] not in ("AND", "OR")
            or not isinstance(saved["data_sha256"], str) or not re.fullmatch("[0-9a-f]{64}", saved["data_sha256"])
            or not isinstance(tumors, list) or not all(isinstance(t, str) for t in tumors)
            or len(set(tumors)) != len(tumors)):
        raise ValueError("Invalid dataset filters.")
    if name == "TCGA":
        if (saved["collection"] != "TCGA" or saved["exclude"] or not tumors
                or not isinstance(requested, str) or requested != selection.PANCANCER and tumors != [requested]
                or saved["endpoint"] not in selection.ENDPOINT_LABELS):
            raise ValueError("Invalid TCGA selection.")
    elif (name not in LUNG_COHORTS or saved["collection"] != selection.LUNG_COLLECTION
          or tumors or requested is not None
          or saved["exclude"] and name not in ("Alcala-Carcinoid", "Rousseaux-Mixed(non-NE)")
          or saved["endpoint"] not in (("OS", "DFI") if name == "Rousseaux-Mixed(non-NE)" else ("OS",))):
        raise ValueError("Unknown lung dataset or survival endpoint.")
    filters = saved["subtypes"]
    if not isinstance(filters, dict) or len(filters) > 200:
        raise ValueError("Invalid subtype selection.")
    for values in filters.values():
        if (not isinstance(values, list) or not values or len(values) > 10000
                or not all(type(v) in (str, int, float, bool, type(None)) for v in values)
                or len(set(values)) != len(values)):
            raise ValueError("Invalid subtype values.")


def preview(document, root: Path) -> Preview:
    """Validate against the currently installed data without modifying any widgets."""
    saved = document["cohort"]
    name, endpoint = saved["dataset"], saved["endpoint"]
    tumors = tuple(saved["tumor_types"])
    if name == "TCGA":
        from .tcga import tcga_available_endpoints, tcga_with_endpoint

        available = selection.available_tcga_types(root)
        if tuple(t for t in available if t in tumors) != tumors:
            raise ValueError("The saved tumor types are unavailable in this installation.")
        data = selection.tcga_for_filters(root, tumors)
        if endpoint not in (tcga_available_endpoints(data) or ("OS",)):
            raise ValueError("This survival endpoint is unavailable for the selected tumors.")
        data = tcga_with_endpoint(data, endpoint)
    else:
        data = selection.cached_cohort(root, name, endpoint, saved["exclude"], tumors)
    for field, selected in saved["subtypes"].items():
        if field not in data.subtype_fields:
            raise ValueError("A saved subtype field is no longer available.")
        options = subtype_options(data.annotations[field])
        if len(options) <= 1 or not set(selected).issubset(options):
            raise ValueError("A saved subtype option is no longer available.")
    samples = subtype_samples(data, saved["subtypes"], mode=saved["combine_fields"])
    if not len(samples):
        raise ValueError("The saved filters no longer match any samples.")
    genes = document["selection"]["genes"]
    check_selection_size(len(samples), len(genes))
    if name == "TCGA" and not data.expression.shape[0]:
        data = selection.admitted_tcga(root, data, tumors, samples, preview=True)
    present = data.expression.index[data.expression.index.isin(genes)].tolist()
    if not present:
        raise ValueError("The saved genes are unavailable in this cohort.")
    digest, measured = _fingerprint(data, samples, present, document["clustering"], saved["data_sha256"])
    if not measured:
        raise ValueError("There are no measured genes for this selection.")
    matches = (measured == len(genes) and present == genes and len(samples) == saved["sample_count"]
               and digest == saved["data_sha256"])
    return Preview(document, data.cache_token, len(samples), measured, matches)


def cohort_widgets(saved):
    """Translate semantic settings to known widget keys, never use keys from an upload."""
    cohort, tumors, exclude = saved["dataset"], tuple(saved["tumor_types"]), saved["exclude"]
    scope = (cohort, tumors, exclude)
    state = {"active_collection": saved["collection"], f"subtype_mode:{scope}": saved["combine_fields"]}
    if cohort == "TCGA":
        requested = saved["cancer_type"]
        state.update(tcga_tumor_type=requested, tcga_endpoint=saved["endpoint"])
        state[f"tcga_loaded_types:{requested}"] = list(tumors)
    else:
        state["active_dataset"] = cohort
        if cohort == "Alcala-Carcinoid":
            state["alcala_exclusion"] = exclude
        if cohort == "Rousseaux-Mixed(non-NE)":
            state.update(rousseaux_exclusion=exclude, rousseaux_endpoint=saved["endpoint"])
    for key, values in saved["subtypes"].items():
        state[f"subtype:{scope}:{key}"] = values
    return state
