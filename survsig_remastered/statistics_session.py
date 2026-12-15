"""Small session-owned clinical results keyed independently of expression and survival."""

from __future__ import annotations

from dataclasses import dataclass, field

import numpy as np
import pandas as pd

from .analysis_data_cache import cache_analysis_data
from .cohort import CohortData
from .finder_core import FinderCache, fingerprint
from .results_export import CsvResult
from .ssgsea_cox_model import AGE_FIELDS, _MISSING
from .statistics_cox_model import AGE_SOURCES, grouping_source, statistics_cox_sources

_MOLECULAR = {
    "NAPY", "EMT", "NE", "Molecular_Subtypes", "Molecular_clusters", "Merged_Mol_clusters",
    "cluster_LNET", "cluster_LNEN", "SurvSig_Mol.Subtype",
}
_MISSING_LABELS = {label.casefold() for label in _MISSING} | {"unknown", "n/a", "not available"}
EXPLORATORY = "Exploratory · feature selection used this outcome"


def sample_labels(samples: pd.DataFrame | None, data: CohortData) -> pd.Series:
    if samples is None or samples.empty:
        return pd.Series(dtype=str, name="Cluster")
    if not samples.index.is_unique or not samples.index.isin(data.annotations.index).all():
        raise ValueError("Sample clusters must have unique identifiers from the current cohort.")
    labels = samples["Cluster"].dropna().astype(str).loc[lambda s: s.str.strip().ne("")]
    if annotation := samples.attrs.get("sample_annotation"):
        from .sample_grouping import MISSING_GROUP

        # A gray point on the scatter is not a measured category for inference.
        labels = labels.loc[labels.ne(MISSING_GROUP)]
        labels.attrs["sample_annotation"] = annotation
    return labels


def finder_outcome(exports: dict, data: CohortData) -> str:
    """Check the current handoff for overlap with the independent ranking sample set."""
    return finder_field(exports, data.cohort)


def finder_field(exports: dict, cohort: str) -> str:
    settings = exports.get("finder_settings.csv")
    if settings is None or settings.table.empty:
        return ""
    run = settings.table.iloc[0]
    if (run["Reference"] != cohort or not run.get("Ranking samples", 0)
            or run.get("Overlapping ranking samples") == 0):
        return ""
    field_name = run.get("Clinical detail", "")
    return "Age" if field_name in (*AGE_FIELDS, AGE_SOURCES.get(cohort)) else field_name


def _sources(data: CohortData) -> dict[str, str]:
    # The cohort's selectable subtypes and known clinical fields are curated.
    # Never infer covariates from patient IDs, follow-up, or endpoint columns.
    fields = (*data.subtype_fields, *statistics_cox_sources(data).values())
    excluded = {"Cluster", "Time", "Status", *AGE_FIELDS}
    sources = {f: f for f in fields if f in data.annotations and f not in excluded}
    for age in (*AGE_FIELDS, AGE_SOURCES.get(data.cohort)):
        if age in data.annotations:
            sources["Age"] = age
            break
    return sources


def origin(name: str) -> str:
    return "Molecular" if name.startswith("ST-") or name in _MOLECULAR else "Clinical"


def _revision(frame: pd.DataFrame) -> bytes:
    # Hash only the relevant clinical values, including their sample order.
    return fingerprint(tuple(frame.columns), tuple(map(str, frame.dtypes)),
                       pd.util.hash_pandas_object(frame, index=True).to_numpy())


def _features(raw: pd.DataFrame, *, minimum_levels: int = 2):
    columns, excluded = {}, {}
    for name, values in raw.items():
        if name == "Age":
            values = pd.to_numeric(values, errors="coerce").astype(float)
            values = values.where(np.isfinite(values))
        else:
            values = values.astype("string").str.strip()
            values = values.mask(values.str.casefold().isin(_MISSING_LABELS) | values.str.startswith("NA_"))
        if values.nunique() < minimum_levels:
            excluded[name] = "One observed value" if values.notna().any() else "No observed values"
        else:
            columns[name] = values
    return pd.DataFrame(columns, index=raw.index), excluded


@cache_analysis_data(max_entries=2)
def _annotation_tracks(_raw: pd.DataFrame, revision: bytes) -> pd.DataFrame:
    # Even constant fields remain informative after filtering to one subtype.
    return _features(_raw, minimum_levels=1)[0]


def standalone_annotations(annotations: pd.DataFrame, sources: dict[str, str]) -> pd.DataFrame:
    """Keep the filtered sample order without requiring expression, survival or cluster data."""
    raw = annotations[[source for field, source in sources.items() if field != "Age"]]
    return _annotation_tracks(raw, _revision(raw))


@dataclass(frozen=True)
class Options:
    yates: bool = True
    resamples: int = 9999
    seed: int = 42


@dataclass
class AssociationSession:
    # Reuse the Finder's byte-bounded, expiring LRU implementation with a
    # completely separate store. No expression matrix, chart or model is retained.
    cache: FinderCache = field(default_factory=lambda: FinderCache(max_entries=48, max_bytes=8 * 1024**2))
    current: tuple | None = None

    def inputs(self, data, labels):
        # The annotation used to define groups cannot also be an association test.
        annotation = labels.attrs.get("sample_annotation")
        grouping = grouping_source(data, annotation)
        sources = {key: value for key, value in _sources(data).items() if value != grouping}
        raw = data.annotations.loc[labels.index, list(sources.values())]
        raw.columns = list(sources)
        base = fingerprint("clinical-v2", data.cohort, data.cache_token, annotation, tuple(labels.items()))
        source = fingerprint(base, tuple(sources.items()), _revision(raw))
        return base, source, raw

    def features(self, source, raw):
        return self.cache.get_or_compute(("inputs", source), lambda: _features(raw))

    def overview(self, base, features, labels, options):
        from .statistics_associations import association_overview

        key = ("overview", base, _revision(features), options)

        def memo(name, compute):
            values = features[name]
            settings = None if pd.api.types.is_numeric_dtype(values) else options
            entry = ("global", base, _revision(values.to_frame()), settings)
            return self.cache.get_or_compute(entry, compute)

        result = self.cache.get_or_compute(key, lambda: association_overview(
            features, labels, yates=options.yates, resamples=options.resamples, seed=options.seed, memo=memo,
        ))
        return key, result

    def detail(self, base, values, labels, options):
        from .statistics_associations import association_detail

        settings = options if not pd.api.types.is_numeric_dtype(values) else Options()
        key = ("detail", base, _revision(values.to_frame()), settings)
        result = self.cache.get_or_compute(key, lambda: association_detail(
            values, labels, yates=settings.yates, resamples=settings.resamples, seed=settings.seed,
        ))
        return key, result

    def restore(self, source):
        """A hidden view can only re-export the last current, unexpired selection."""
        if self.current is not None:
            revision, overview_key, detail_key, name = self.current
            if revision == source:
                tables = self.cache.get(overview_key)
                detail = self.cache.get(detail_key)
                if tables is not None and (detail_key is None or detail is not None):
                    return *tables, name, detail, overview_key[-1]
            self.current = None
        return None


def export_associations(exports, overview, table, name, detail, options, *, cohort, finder, annotation=None):
    results = overview.copy()
    results["Source"] = results.Variable.map(origin)
    results["Selection note"] = np.where(results.Variable.eq(finder), EXPLORATORY, "")
    exports["statistics_overview.csv"] = CsvResult(results, index=False)
    exports["statistics_table1.csv"] = CsvResult(table, index=False)
    context = {
        "Cohort": cohort, "Variable": name, "Global BH tests": overview.p.notna().sum(),
        "Pairwise BH tests": detail.pairwise.p.notna().sum() if detail is not None else 0,
        "Yates for asymptotic 2x2": options.yates, "Monte Carlo resamples": options.resamples,
        "Seed": options.seed, "Finder outcome in cohort": finder,
        "Selection note": EXPLORATORY if finder in set(overview.Variable) else "",
    }
    if annotation:
        context["Grouping annotation"] = annotation
    exports["statistics_associations.csv"] = CsvResult(pd.DataFrame([context]), index=False)
    if detail is None:
        return
    pairs = detail.pairwise.copy()
    pairs["Variable"] = name
    pairs["Selection note"] = EXPLORATORY if name == finder else ""
    exports["statistics_pairwise.csv"] = CsvResult(pairs, index=False)
    exports["statistics_pairwise_p.csv"] = CsvResult(detail.matrices["p"])
    exports["statistics_pairwise_bh.csv"] = CsvResult(detail.matrices["BH p"])
    for attr in ("counts", "expected", "residuals"):
        values = getattr(detail, attr)
        if not values.empty:
            exports[f"statistics_{attr}.csv"] = CsvResult(values)
