"""Record the parameters applied to each axis, including cached fits."""

import json
from functools import lru_cache
from importlib.metadata import PackageNotFoundError, version
from platform import python_version

import pandas as pd

from .clustering_controls import CONSENSUS_NMF
from .clustering_profile import REMASTERED
from .embedding_parameters import NO_REDUCTION, embedding_defaults
from .legacy_clustering import effective_clustering
from .legacy_embeddings import effective_embedding
from .results_export import SURVSIG_DOI


@lru_cache(maxsize=1)
def _software():
    """Only installation metadata is shared. No run or patient data enters this cache."""
    versions = {"Python": python_version()}
    for package in ("numpy", "pandas", "scipy", "scikit-learn", "umap-learn", "numba",
                    "dynamicTreeCut", "MiniSom", "bignmf", "phate", "gseapy", "statsmodels", "lifelines"):
        try:
            versions[package] = version(package)
        except PackageNotFoundError:
            continue
    return versions


def _axis(settings, shape, seed, uploaded, failure):
    if settings is None:
        return {}, {"method": "Uploaded labels" if uploaded else "Disabled"}
    labels = None
    if getattr(settings, "annotation", None) is not None:
        labels = {"method": "Annotation", "annotation": settings.annotation}
    elif uploaded:
        labels = {"method": "Uploaded labels"}
    if settings.reduction == CONSENSUS_NMF:
        params = embedding_defaults(CONSENSUS_NMF, shape, 2) | settings.reduction_parameters
        if failure:
            params["status"] = "Failed"
        return {}, {"method": CONSENSUS_NMF, "n_clusters": settings.cluster_count,
                    "seed": "Not controlled by the run seed", **params}
    if failure == "embedding":
        return ({"method": settings.reduction, "status": "Failed"},
                labels or {"method": "Not run"})

    method, dimensions, actual_seed, embedding = effective_embedding(
        settings.reduction, shape, settings.dimensions, seed, settings.reduction_parameters,
    )
    if method == "Correlation":
        embedding = {"correlation": embedding["method"]}
    else:
        embedding.update(dimensions=dimensions, seed=actual_seed)
    if settings.reduction == NO_REDUCTION:
        embedding["selection"] = NO_REDUCTION
    embedding["method"] = method
    if labels:
        return embedding, labels
    if failure == "clustering":
        return embedding, {"method": settings.cluster_method, "status": "Failed"}
    clustering = effective_clustering(
        settings.cluster_method, dimensions or shape[0], settings.cluster_count, seed, settings.cluster_parameters,
    )
    return embedding, {"method": settings.cluster_method, **clustering}


def settings_table(context, *, seed, z_clustering, z_heatmap, shape, sample, gene, uploaded,
                   sample_failure=None, gene_failure=None):
    """Report the resolved controls, never an old widget draft or a cached file."""
    from .cohort_references import CDR, GDC, STUDIES

    run = dict(context, profile=REMASTERED, seed=seed, z_score_clustering=z_clustering,
               z_score_heatmap=z_heatmap, samples=shape[0], genes=shape[1], DOI=SURVSIG_DOI)
    if study := STUDIES.get(context.get("cohort")):
        run.update(cohort_publication=study.citation, cohort_reference=study.url)
        if context["cohort"] == "TCGA":
            run.update(expression_source=GDC, endpoint_reference=CDR.url)
    sections = {"Run": run}
    for name, axis, size, labels, failure in (
        ("Sample", sample, shape, False, sample_failure),
        ("Gene", gene, shape[::-1], uploaded, gene_failure),
    ):
        reduction, clustering = _axis(axis, size, seed, labels, failure)
        sections[f"{name} embedding"] = reduction
        sections[f"{name} clustering"] = clustering
    sections["Software"] = _software()
    rows = []
    for section, entries in sections.items():
        for key, value in entries.items():
            if isinstance(value, (list, tuple)):
                value = json.dumps(value, ensure_ascii=False, default=str)
            rows.append((section, key, str(value)))
    return pd.DataFrame(rows, columns=["Section", "Parameter", "Value"])
