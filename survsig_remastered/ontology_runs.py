"""Bounded session snapshots for the active view and the shared CSV download."""

from __future__ import annotations

from collections import OrderedDict
from dataclasses import dataclass
from time import monotonic
from typing import TYPE_CHECKING

import pandas as pd

from .cache_policy import ML_CACHE_TTL_SECONDS
from .ontology_inputs import CLUSTERS, LIST, Audit, Query
from .ontology_stats import (
    DEFAULT_MIN_SIZE,
    Overlaps,
    _retained_bytes,
    enrich,
    filter_results,
    make_cache,
    readjust,
    with_overlaps,
)
from .results_export import CsvResult, DeferredCsvResult

if TYPE_CHECKING:
    from .ontology_reference import Reference

_SIZE_COLUMNS = ["BelowMinSize", "AboveMaxSize"]


@dataclass(frozen=True)
class Run:
    query: Query
    mapping: Audit
    method: str
    maximum: int
    cutoffs: tuple[float, float]
    summary: pd.DataFrame
    settings: pd.DataFrame
    started: float
    minimum: int = DEFAULT_MIN_SIZE
    overlaps: tuple[Overlaps, ...] = ()

    def expanded(self, rows=None) -> pd.DataFrame:
        return with_overlaps(self.summary if rows is None else rows, self.overlaps)

    @property
    def table(self):
        """Complete output for programmatic users. The UI works from the compact summary."""
        return self.expanded()

    def export(self, exports: dict[str, CsvResult]) -> None:
        exports[f"{self.query.filename}_terms.csv"] = DeferredCsvResult(self.expanded, index=False)
        for name, frame in (("mapping", self.mapping.mapping), ("settings", self.settings)):
            exports[f"{self.query.filename}_{name}.csv"] = CsvResult(frame, index=False)

    def size(self) -> int:
        frames = self.summary, self.settings, self.mapping.mapping, self.mapping.counts
        return _retained_bytes(self.overlaps) + sum(int(frame.memory_usage(deep=True).sum()) for frame in frames)


def _settings(query, mapping, table, method, minimum, maximum, cutoffs, size_counts):
    counts = mapping.counts.assign(
        Cohort=query.inputs.cohort, Samples=len(query.inputs.samples), View=CLUSTERS if query.labels else LIST,
        Background=query.background, Selected=len(query.inputs.selected), Measured=len(query.inputs.measured),
        Adjustment=method, MinSize=minimum, MaxSize=maximum, P_cutoff=cutoffs[0], Q_cutoff=cutoffs[1],
    )
    counts[_SIZE_COLUMNS] = size_counts
    family = table.groupby(["Ontology", "Cluster"], sort=False).agg(
        Tested=("ID", "size"), Passing=("passes_filters", "sum"), q_filter_applied=("q_filter_applied", "all")
    )
    counts = counts.join(family, on=["Ontology", "Cluster"])
    for column in ("Tested", "Passing"):
        counts[column] = counts[column].fillna(0).astype(int)
    return counts


class OntologySession:
    """Hold only recent displays alongside the compact numerical memoization.

    Nothing is exported from a previous view until its complete input and
    reference identity have been checked. A cache miss never starts a hidden run.
    """

    def __init__(self):
        self.cache = make_cache(max_bytes=8 * 1024**2)
        self.current: Query | None = None
        self.runs: OrderedDict[Query, tuple[Run, int]] = OrderedDict()
        self.preview: tuple[Query, Audit, float] | None = None

    def forget_custom(self) -> None:
        """Drop private derived data when removing or replacing a GMT upload."""
        for key in [query for query in self.runs if query.references[0][0] == "CUSTOM"]:
            del self.runs[key]
        if self.preview and self.preview[0].references[0][0] == "CUSTOM":
            self.preview = None
        if self.current not in self.runs:
            self.current = None
        self.cache.discard_aspect("CUSTOM")

    def get(self, query: Query) -> Run | None:
        self.prune()
        entry = self.runs.get(query)
        if entry is None:
            return None
        self.runs.move_to_end(query)
        return entry[0]

    def prune(self):
        cutoff = monotonic() - ML_CACHE_TTL_SECONDS
        for key in [key for key, (run, _) in self.runs.items() if run.started <= cutoff]:
            del self.runs[key]
        if self.preview is not None and self.preview[2] <= cutoff:
            self.preview = None
        if self.current not in self.runs:
            self.current = None
        self.cache.prune_expired()

    def apply(self, query: Query, refs: tuple[Reference, ...], mapping: Audit, method: str, maximum: int,
              cutoffs: tuple[float, float], *, requested: bool, minimum: int = DEFAULT_MIN_SIZE) -> Run | None:
        self.current = None
        prior = self.get(query)
        if not requested and prior is None:
            return None
        if prior is not None and (minimum, maximum) == (prior.minimum, prior.maximum):
            if prior.cutoffs == cutoffs and prior.method == method:
                self.current = query
                return prior
            table = prior.summary if prior.method == method else readjust(prior.summary, method)
            overlaps = prior.overlaps
            started = prior.started
            size_counts = prior.settings[_SIZE_COLUMNS]
        else:
            # Remove the old display first, including on failure.
            self.runs.pop(query, None)
            started = monotonic()
            exclusions = {}
            hits = []
            frames = [
                enrich(ref, query.universe, query.groups, maximum, method, cache=self.cache,
                       minimum=minimum, exclusions=exclusions, overlaps=hits) for ref in refs
            ]
            overlaps = tuple(hits)
            size_counts = [exclusions[row.Ontology, row.Cluster] for row in mapping.counts.itertuples()]
            nonempty = [frame for frame in frames if not frame.empty]
            table = pd.concat(nonempty, ignore_index=True) if nonempty else frames[0]
        table = filter_results(table, *cutoffs)
        settings = _settings(query, mapping, table, method, minimum, maximum, cutoffs, size_counts)
        result = Run(query, mapping, method, maximum, cutoffs, table, settings, started, minimum, overlaps)
        size = result.size()
        self.runs.pop(query, None)
        # A single large active table still has to support filters and the ZIP.
        # Retain no second display alongside it and evict it on the next run.
        while self.runs and (len(self.runs) >= 4 or
                             size + sum(n for _, n in self.runs.values()) > 24 * 1024**2):
            self.runs.popitem(last=False)
        self.runs[query] = result, size
        self.current = query
        return result

