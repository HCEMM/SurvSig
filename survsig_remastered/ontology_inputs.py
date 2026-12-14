"""Exact gene inputs and mapping audit for human over-representation tests."""

from __future__ import annotations

from dataclasses import dataclass
from typing import TYPE_CHECKING

import pandas as pd

if TYPE_CHECKING:
    from .analysis_clustering import ClusterResults
    from .cohort import CohortData
    from .ontology_reference import Reference

LIST = "Gene List"
CLUSTERS = "Gene Clusters"
COHORT = "Measured cohort genes"
SELECTED = "Selected gene list"


def cluster_members(results: ClusterResults, selected: tuple[str, ...]) -> dict[str, tuple[str, ...]]:
    """Only real, active row groups. Never use the sample axis or a synthetic All Genes group."""
    if not results.gene_clusters_active or results.genes is None or results.genes.empty:
        return {}
    labels = results.genes["Cluster"]
    if not labels.index.is_unique or labels.isna().any() or not labels.index.isin(selected).all():
        raise ValueError("Check gene labels in Clustering. Each group member must be a unique selected gene.")
    groups = {}
    for label, rows in labels.groupby(labels, sort=False, observed=True):
        name = str(label)
        if not name.strip() or name in groups:
            raise ValueError("Gene cluster names must be distinct and non-empty.")
        groups[name] = tuple(rows.index)
    return groups


@dataclass(frozen=True)
class Inputs:
    cohort: str
    revision: str | None
    samples: tuple[str, ...]
    measured: tuple[str, ...]
    selected: tuple[str, ...]
    clusters: tuple[tuple[str, tuple[str, ...]], ...]

    @classmethod
    def from_cohort(cls, data: CohortData, selected: tuple[str, ...], clusters: dict):
        return cls(data.cohort, data.cache_token, tuple(data.expression.columns),
                   tuple(data.expression.index), selected, tuple(clusters.items()))


@dataclass(frozen=True)
class Query:
    inputs: Inputs
    background: str
    labels: tuple[str, ...]
    references: tuple[tuple[str, str], ...]

    def __post_init__(self):
        if self.background not in (COHORT, SELECTED) or (not self.labels and self.background != COHORT):
            raise ValueError("Only gene clusters can use the selected list as background.")
        if self.labels and not set(self.labels).issubset(dict(self.inputs.clusters)):
            raise ValueError("A selected gene cluster is no longer available.")

    @property
    def universe(self) -> tuple[str, ...]:
        return self.inputs.selected if self.background == SELECTED else self.inputs.measured

    @property
    def groups(self) -> dict[str, tuple[str, ...]]:
        if not self.labels:
            return {LIST: self.inputs.selected}
        return {key: genes for key, genes in self.inputs.clusters if key in self.labels}

    @property
    def filename(self) -> str:
        source = self.references[0][0] if len(self.references) == 1 else "ALL"
        database = {"MEDICUS": "kegg_medicus", "CUSTOM": "custom", "KEGG": "kegg",
                    "REACTOME": "reactome"}.get(source, f"go_{source.lower()}")
        mode = "list" if not self.labels else "clusters_list" if self.background == SELECTED else "clusters_cohort"
        return f"ontology_{database}_{mode}"


@dataclass(frozen=True)
class Audit:
    mapping: pd.DataFrame
    counts: pd.DataFrame


def audit(query: Query, references: tuple[Reference, ...]) -> Audit:
    """Count input symbols and unique eligible Entrez IDs explicitly, before term-size filtering."""
    rows, counts = [], []
    labels = {gene: label for label, genes in query.inputs.clusters for gene in genes}
    groups = query.groups
    for ref in references:
        annotated = set(ref.gene_ids)
        background = {gid for symbol in query.universe for gid in ref.symbols.get(symbol, ()) if gid in annotated}
        eligible = {}
        for gene in query.inputs.selected:
            ids = ref.symbols.get(gene, ())
            keep = tuple(gid for gid in ids if gid in background)
            eligible[gene] = keep
            label = labels.get(gene, "") if query.labels else LIST
            rows.append((ref.aspect, gene, label, label in groups, "/".join(ids), len(ids) > 1, "/".join(keep),
                         "Annotated" if keep else "Unannotated" if ids else "Unmapped"))
        for label, genes in groups.items():
            n = len({gid for gene in genes for gid in eligible[gene]})
            status = ("Empty background" if not background else "No annotated genes" if not n
                      else "Group equals background" if n == len(background) else "Eligible")
            counts.append((ref.aspect, ref.release, ref.revision, label, len(genes),
                           sum(bool(ref.symbols.get(g)) for g in genes), sum(bool(eligible[g]) for g in genes),
                           n, len(query.universe), len(background), status))
    groups_frame = pd.DataFrame(counts, columns=["Ontology", "Release", "Revision", "Cluster", "Input genes",
                                                 "Mapped genes", "Annotated genes", "n", "Background genes",
                                                 "N", "Status"])
    if len(references) == 1 and references[0].metadata:
        groups_frame = groups_frame.assign(**dict(references[0].metadata))
    return Audit(
        pd.DataFrame(rows, columns=["Ontology", "Symbol", "Cluster", "In query", "EntrezID", "Multiple IDs",
                                    "Annotated IDs", "Mapping"]),
        groups_frame,
    )

