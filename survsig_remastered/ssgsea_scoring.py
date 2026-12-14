"""Shared full-background ssGSEA for the current Clustering samples."""

from __future__ import annotations

from collections.abc import Mapping, Sequence
from functools import partial
from hashlib import sha256
from importlib.metadata import version
from typing import TYPE_CHECKING

import numpy as np
import pandas as pd
import streamlit as st
from streamlit.runtime.scriptrunner import get_script_run_ctx

from .cohort import CohortData
from .numerical_cache import NumericalCache

if TYPE_CHECKING:
    from .analysis_clustering import ClusterResults


_GSEAPY_VERSION = version("gseapy")
_CACHE_SLOT = "_ssgsea_score_cache"
_GeneSets = Mapping[str, Sequence[str]]
_SCORE_BLOCK = 256


def gene_sets(results: ClusterResults) -> dict[str, tuple[str, ...]]:
    """Keep uploaded or fitted labels and include the whole selected signature."""
    genes = results.genes
    if genes is None or genes.empty:
        return {}
    if not genes.index.is_unique or genes.index.hasnans:
        raise ValueError("Clustering must assign each gene exactly once.")
    sets = {}
    if results.gene_clusters_active:
        labels = genes["Cluster"]
        if labels.isna().any() or labels.astype(str).str.strip().eq("").any():
            raise ValueError("Each gene needs a cluster label.")
        for label, rows in genes.groupby("Cluster", observed=True):
            name = str(label)
            if name in sets or name == "All Genes":
                raise ValueError("Use unique gene cluster names. All Genes is reserved for the full selection.")
            sets[name] = tuple(rows.index.astype(str))
    sets["All Genes"] = tuple(genes.index.astype(str))
    return sets


def _members(background: pd.Index, sets: _GeneSets) -> dict[str, tuple[str, ...]]:
    if not sets:
        raise ValueError("Select at least one gene set from Clustering.")
    matched = {}
    for name, genes in sets.items():
        members = tuple(dict.fromkeys(gene for gene in genes if gene in background))
        if not 0 < len(members) < len(background):
            raise ValueError(f"{name} must match at least one gene and leave at least one background gene.")
        matched[name] = members
    return matched


def _normalization(value: str | None) -> str | None:
    return None if value == "None" else value


def score_key(
    data: CohortData, sample_ids: Sequence[str], sets: _GeneSets, seed: int = 42,
    sample_norm: str | None = None, correl_norm: str | None = None, weight: float = 0.25,
) -> str | None:
    """Identify a joint NES run without reading expression values or endpoint data."""
    if not data.cache_token:
        return None
    members = _members(data.expression.index, sets)
    return _revision(data, sample_ids, members, seed, sample_norm, correl_norm, weight)


def _revision(data, sample_ids, members, seed, sample_norm, correl_norm, weight) -> str:
    # TCGA scopes share a source revision but can have different gene backgrounds.
    scope = tuple(data.expression.columns) if data.cohort == "TCGA" else ()
    inputs = (
        "ssgsea-v1", _GSEAPY_VERSION, data.cohort, data.cache_token, scope,
        tuple(data.expression.index), tuple(sample_ids),
        tuple(sorted((name, sorted(genes)) for name, genes in members.items())),
        int(seed), _normalization(sample_norm), _normalization(correl_norm), float(weight),
    )
    return sha256(repr(inputs).encode()).hexdigest()


def _blocked_scores(expression, samples, options):
    """Keep the original GSEApy scorer but avoid retaining every sample's gene ranking."""
    from gseapy import SingleSampleGSEA
    from gseapy.gse import ssgsea_rs

    # GSEApy 1.3.2 prepares each sample independently. Use its own input checks,
    # normalization and GMT matching. Only the raw ES must cross block boundaries.
    engine = SingleSampleGSEA(data=expression, threads=4, **options)
    positions = expression.columns.get_indexer(samples)
    columns = {name: j for j, name in enumerate(engine.gene_sets)}
    raw = np.full((len(samples), len(columns)), np.nan)
    for start in range(0, len(samples), _SCORE_BLOCK):
        ids = positions[start:start + _SCORE_BLOCK]
        selection = slice(ids[0], ids[-1] + 1) if np.all(np.diff(ids) == 1) else ids
        engine.data = expression.iloc[:, selection]
        values = engine.norm_samples(engine.load_data())
        if not values.columns.equals(engine.data.columns) or not values.index.equals(expression.index):
            raise ValueError("Unexpected change to the scoring background or sample order.")
        if start == 0:
            engine._gene_isupper = engine.check_uppercase(values.index.values)
            gmt = engine.load_gmt(values.index.values, engine.gene_sets)
            names = values.index.tolist()
            if not engine._gene_isupper and engine._gene_toupper:
                names = [str(gene).upper() for gene in names]
        # Skip .tolist() and the unused leading-edge reports and sorted indices.
        result = ssgsea_rs(
            names, np.ascontiguousarray(values), gmt, engine.weight, engine.min_size,
            engine.max_size, 0, engine.correl_type, engine._threads, engine.seed,
        )
        for item in result.summaries:
            raw[start + item.index, columns[item.term]] = item.es
        del result, values

    # With no permutations GSEApy divides by the range over *all* sets and
    # samples. A per-block NES would change the score and downstream cutoffs.
    span = np.fmax.reduce(raw, axis=None) - np.fmin.reduce(raw, axis=None)
    with np.errstate(invalid="ignore", divide="ignore"):
        raw /= span
    return pd.DataFrame(raw, index=samples, columns=list(columns)), gmt


def _run(expression, samples, members, seed, sample_norm, correl_norm, weight):
    from gseapy import ssgsea

    options = dict(
        gene_sets={name: list(genes) for name, genes in members.items()},
        sample_norm_method=sample_norm, correl_norm_type=correl_norm,
        min_size=1, max_size=len(expression.index) - 1, weight=weight, seed=seed,
        format="dataframe", outdir=None,
    )
    try:
        if len(samples) > _SCORE_BLOCK and _GSEAPY_VERSION == "1.3.2":
            scores, gmt = _blocked_scores(expression, samples, options)
        else:
            # Keep the public API for small inputs and unverified GSEApy versions.
            matrix = expression if expression.columns.equals(samples) else expression.loc[:, samples]
            result = ssgsea(data=matrix, **options)
            gmt = result.gmt
            table = result.res2d.pivot(index="Name", columns="Term", values="NES")
            scores = table.loc[samples, list(members)].astype(float)
    except (ArithmeticError, LookupError, TypeError, ValueError) as error:
        raise ValueError(f"ssGSEA scoring failed. {error}") from error
    scores = scores.where(np.isfinite(scores))
    if not scores.notna().any().any():
        raise ValueError("No finite NES values were returned. Check gene expression and scoring settings.")
    scores.index.name = "Sample ID"
    scores.columns.name = None
    return scores, {name: len(gmt[name]) for name in members}


def score_sets(
    data: CohortData, sample_ids: Sequence[str], sets: _GeneSets, seed: int = 42,
    sample_norm: str | None = None, correl_norm: str | None = None, weight: float = 0.25,
) -> pd.DataFrame:
    """Return sample-by-set NES and per-set counts in attrs['matched_genes']."""
    samples = pd.Index(sample_ids)
    if samples.empty or samples.hasnans or not samples.is_unique or not samples.isin(data.expression.columns).all():
        raise ValueError("Choose unique Clustering sample IDs present in the expression cohort.")
    sample_norm = _normalization(sample_norm)
    correl_norm = _normalization(correl_norm)
    if sample_norm not in (None, "rank", "log", "log_rank") or correl_norm not in (None, "rank", "symrank", "zscore"):
        raise ValueError("Choose supported ssGSEA normalization methods.")
    if not 0 <= weight <= 1:
        raise ValueError("Choose an ssGSEA weight from 0 to 1.")

    members = _members(data.expression.index, sets)
    run = partial(_run, data.expression, samples, members, seed, sample_norm, correl_norm, weight)
    if data.cache_token and get_script_run_ctx(suppress_warning=True) is not None:
        if _CACHE_SLOT not in st.session_state:
            st.session_state[_CACHE_SLOT] = NumericalCache(max_entries=8, max_bytes=32 * 1024**2)
        key = _revision(data, samples, members, seed, sample_norm, correl_norm, weight)
        cache = st.session_state[_CACHE_SLOT]
        scores, counts = cache.fit(
            key, run, "Calculating ssGSEA…", size_hint=lambda result: result[0].values.nbytes,
        )
    else:
        scores, counts = run()
    return _ordered(scores, counts, members)


def cached_scores(key: str, names: Sequence[str]) -> pd.DataFrame | None:
    """Expose the current scores for downloads while another tab is open."""
    cache = st.session_state.get(_CACHE_SLOT)
    if cache is None:
        return None
    if hasattr(cache, "get"):
        cached = cache.get(key)
    else:
        # A live session may predate NumericalCache.get. Its original lookup
        # still checks expiry and ignores None on a miss. Never score here.
        cached = cache.fit(key, lambda: None, "Reading ssGSEA scores…")
    return None if cached is None else _ordered(*cached, names)


def _ordered(scores, counts, members):
    if list(scores.columns) != list(members):
        scores = scores.loc[:, list(members)]
    scores.attrs["matched_genes"] = {name: counts[name] for name in members}
    return scores
