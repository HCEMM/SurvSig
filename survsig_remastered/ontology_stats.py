"""Local over-representation tests, one independent family per group and aspect."""

from __future__ import annotations

from collections import OrderedDict
from hashlib import sha256
from sys import getsizeof
from time import monotonic
from typing import TYPE_CHECKING, NamedTuple

import numpy as np
import pandas as pd
from scipy.stats import hypergeom
from statsmodels.stats.multitest import multipletests

from .cache_policy import ML_CACHE_TTL_SECONDS

if TYPE_CHECKING:
    from .ontology_reference import Reference


_METHODS = {
    "BH": "fdr_bh", "BY": "fdr_by", "bonferroni": "bonferroni", "holm": "holm",
    "hochberg": "simes-hochberg", "hommel": "hommel", "none": None,
}
DEFAULT_MIN_SIZE = 10
_MAX_SIZE = 1000
_BATCH = 16
_TYPES = {
    "Cluster": object, "Ontology": object, "ID": object, "Description": object,
    "Count": np.int32, "n": int, "M": np.int32, "N": int,
    "GeneRatio": float, "BgRatio": float, "pvalue": float, "p.adjust": float,
    "qvalue": float, "q_filter_applied": bool, "geneID": object, "EntrezID": object,
}


class _Family(NamedTuple):
    min_size: int
    max_size: int
    selected: np.ndarray
    q: np.ndarray
    method: str
    adjusted: np.ndarray
    below: int
    above: int


class _Tests(NamedTuple):
    rows: np.ndarray
    counts: np.ndarray
    p: np.ndarray
    over_limit: int
    family: _Family | None = None


class _Background(NamedTuple):
    created: float
    mask: np.ndarray
    sizes: np.ndarray
    tests: OrderedDict[bytes, _Tests]


def _retained_bytes(value) -> int:
    """Include pack keys, containers and the buffers behind any NumPy views."""
    size = getsizeof(value)
    if isinstance(value, np.ndarray) and value.base is not None:
        size += _retained_bytes(value.base)
    elif isinstance(value, tuple):
        size += sum(_retained_bytes(item) for item in value)
    elif isinstance(value, dict):
        size += sum(_retained_bytes(k) + _retained_bytes(v) for k, v in value.items())
    return size


class OntologyCache:
    """Session-owned LRU. A pack shares one background across all its gene sets."""

    def __init__(self, *, max_bytes: int, max_entries: int):
        self.max_bytes = max_bytes
        self.max_entries = max_entries
        self.cache: OrderedDict[tuple, _Background] = OrderedDict()

    @property
    def size(self) -> int:
        return _retained_bytes(self.cache) if self.cache else 0

    def prune_expired(self) -> None:
        cutoff = monotonic() - ML_CACHE_TTL_SECONDS
        for key in [key for key, pack in self.cache.items() if pack.created <= cutoff]:
            del self.cache[key]

    def discard_aspect(self, aspect: str) -> None:
        for key in [key for key in self.cache if key[1] == aspect]:
            del self.cache[key]

    def get(self, key: tuple) -> _Background | None:
        self.prune_expired()
        if key in self.cache:
            self.cache.move_to_end(key)
            pack = self.cache[key]
            # Reuse the read-only numbers, committing new groups only on success.
            return pack._replace(tests=pack.tests.copy())
        return None

    def put(self, key: tuple, pack: _Background) -> None:
        # Drop the least recent sets if even one background exceeds the budget.
        used = _retained_bytes(key) + _retained_bytes(pack)
        while pack.tests and used > self.max_bytes:
            old_key, old_tests = pack.tests.popitem(last=False)
            used -= _retained_bytes(old_key) + _retained_bytes(old_tests)
        if used > self.max_bytes:
            return
        self.cache[key] = pack
        self.cache.move_to_end(key)
        while self.cache and (len(self.cache) > self.max_entries or self.size > self.max_bytes):
            self.cache.popitem(last=False)


def make_cache(*, max_bytes: int = 32 * 1024**2, max_entries: int = 8) -> OntologyCache:
    """Create one bounded cache for a single session, never shared across users."""
    return OntologyCache(max_bytes=max_bytes, max_entries=max_entries)


def _background(ref: Reference, symbols: tuple[str, ...]) -> _Background:
    mapped = {gene for symbol in symbols for gene in ref.symbols.get(symbol, ())}
    mask = np.fromiter((gene in mapped for gene in ref.gene_ids), dtype=bool, count=len(ref.gene_ids))
    sizes = ref.matrix @ mask.astype(np.int32)
    return _Background(monotonic(), mask, sizes, OrderedDict())


def _members(ref: Reference, symbols: tuple[str, ...], positions: dict[str, int]) -> dict[int, list[str]]:
    # Keep every selected name for a given Entrez ID, but count that ID only once.
    members = {}
    for symbol in sorted(set(symbols)):
        for gene in ref.symbols.get(symbol, ()):
            if gene in positions:
                members.setdefault(positions[gene], []).append(symbol)
    return members


def _raw_tests(ref: Reference, background: _Background, keys: list[bytes]) -> None:
    """Batch only new sets. Compute raw tails once for all selectable term sizes."""
    n_background = int(background.mask.sum())
    eligible = background.sizes <= _MAX_SIZE
    for start in range(0, len(keys), _BATCH):
        batch = keys[start:start + _BATCH]
        membership = np.zeros((len(ref.gene_ids), len(batch)), dtype=np.int32)
        lengths = np.empty(len(batch), dtype=np.int32)
        for i, key in enumerate(batch):
            columns = np.frombuffer(key, np.int32)
            membership[columns, i] = 1
            lengths[i] = columns.size
        counts = ref.matrix @ membership
        # Terms above the selectable range still count as exclusions. They never
        # need a tail probability, cached gene count or membership row.
        over_limit = np.count_nonzero(counts[~eligible], axis=0)
        # The same (k, M, n) occurs very often. Evaluate its tail once for
        # this N, then restore every term before correcting each family.
        group, rows = np.nonzero((counts.T > 0) & eligible)
        counts = counts[rows, group]
        margins = np.column_stack((counts, background.sizes[rows], lengths[group]))
        unique, inverse = np.unique(margins, axis=0, return_inverse=True)
        k, m, n = unique.T
        p = hypergeom.sf(k - 1, n_background, m, n)[inverse.ravel()] if k.size else np.empty(0)
        ends = np.bincount(group, minlength=len(batch)).cumsum()
        first = 0
        for i, key in enumerate(batch):
            # Own each buffer so an evicted group can be freed independently.
            selection = slice(first, ends[i])
            background.tests[key] = _Tests(
                rows[selection].astype(np.int32), counts[selection].copy(), p[selection].copy(),
                int(over_limit[i]),
            )
            first = ends[i]


def _qvalues(p: np.ndarray) -> np.ndarray:
    """Storey q-values with fixed lambda 0.05 and the inclusive null tail."""
    lam = 0.05
    null_count = np.count_nonzero(p >= lam)
    if not null_count:
        return np.full(p.shape, np.nan)
    pi0 = min(1.0, null_count / (len(p) * (1 - lam)))
    order = np.argsort(p)[::-1]
    q = np.empty_like(p)
    q[order] = pi0 * np.minimum.accumulate(p[order] * len(p) / np.arange(len(p), 0, -1))
    return q


def _adjust(p: np.ndarray, method: str) -> np.ndarray:
    if not p.size or method == "none":
        return p
    if method == "holm":
        # Direct Holm step-down avoids statsmodels' full-process gc.collect()
        # on each cluster. Reuse its ascending order and cumulative maximum.
        order = np.argsort(p)
        adjusted = np.empty_like(p)
        step = p[order] * np.arange(len(p), 0, -1)
        adjusted[order] = np.minimum(np.maximum.accumulate(step), 1.0)
        return adjusted
    return multipletests(p, method=_METHODS[method])[1]


def _family(tests: _Tests, sizes: np.ndarray, minimum: int, max_size: int, method: str) -> _Family:
    previous = tests.family
    if previous is not None and (previous.min_size, previous.max_size) == (minimum, max_size):
        if previous.method == method:
            return previous
        return previous._replace(method=method, adjusted=_adjust(tests.p[previous.selected], method))
    sizes = sizes[tests.rows]
    small, large = sizes < minimum, sizes > max_size
    selected = ~(small | large)
    p = tests.p[selected]
    return _Family(minimum, max_size, selected, _qvalues(p), method, _adjust(p, method),
                   int(np.count_nonzero(small)), tests.over_limit + int(np.count_nonzero(large)))


class Overlaps(NamedTuple):
    """Compact row-local hits for a single aspect and group, independent of the reference cache."""

    indptr: np.ndarray
    indices: np.ndarray
    ids: tuple[str, ...]
    names: tuple[tuple[str, ...], ...]

    def strings(self, row):
        hits = self.indices[self.indptr[row]:self.indptr[row + 1]]
        symbols = dict.fromkeys(symbol for i in hits for symbol in self.names[i])
        return "/".join(symbols), "/".join(self.ids[i] for i in hits)


def _overlap(ref: Reference, rows: np.ndarray, columns: np.ndarray, members: dict[int, list[str]]) -> Overlaps:
    hits = ref.matrix[rows][:, columns]
    hits.sort_indices()
    return Overlaps(hits.indptr, hits.indices, tuple(ref.gene_ids[i] for i in columns),
                    tuple(tuple(members[i]) for i in columns))


def with_overlaps(rows: pd.DataFrame, families: tuple[Overlaps, ...]) -> pd.DataFrame:
    """Expand just the requested rows using their offsets in the original result."""
    if rows.empty:
        return rows
    ends = np.cumsum([len(family.indptr) - 1 for family in families])
    offsets = rows.index.to_numpy()
    blocks = np.searchsorted(ends, offsets, side="right")
    local = offsets - np.r_[0, ends][blocks]
    genes, ids = zip(*(families[block].strings(row) for block, row in zip(blocks, local, strict=True)))
    output = rows.copy(deep=False)
    position = output.columns.get_loc("q_filter_applied") + 1
    output.insert(position, "geneID", genes)
    output.insert(position + 1, "EntrezID", ids)
    return output


def readjust(table: pd.DataFrame, method: str) -> pd.DataFrame:
    """Reuse the tested population, term memberships and raw tails for a correction-only edit."""
    if method not in _METHODS:
        raise ValueError("Choose a supported p-value adjustment method.")
    raw = table.pvalue.to_numpy()
    adjusted = np.empty_like(raw)
    for positions in table.groupby(["Ontology", "Cluster"], sort=False).indices.values():
        adjusted[positions] = _adjust(raw[positions], method)
    return table.assign(**{"p.adjust": adjusted})


def enrich(
    ref: Reference, background: tuple[str, ...], groups: dict[str, tuple[str, ...]],
    max_size: int = 500, method: str = "BH", *, cache: OntologyCache | None = None,
    minimum: int = DEFAULT_MIN_SIZE, exclusions: dict[tuple[str, str], tuple[int, int]] | None = None,
    overlaps: list[Overlaps] | None = None,
) -> pd.DataFrame:
    """Test symbol groups against their mapped, annotated Entrez background.

    Each call covers one aspect. Labels, names and cutoffs do not enter the
    statistical cache. Empty or population-sized queries have no test family.
    If supplied, exclusions records overlapping terms below and above the
    requested size range per (aspect, group), including empty test families.
    Pass an overlap list to defer expanding gene and Entrez strings until a
    particular term or the complete CSV is requested.
    """
    if method not in _METHODS:
        raise ValueError("Choose a supported p-value adjustment method.")
    if not 1 <= minimum <= max_size <= _MAX_SIZE:
        raise ValueError(f"Term sizes must satisfy 1 ≤ minimum ≤ maximum ≤ {_MAX_SIZE}.")
    pack = None
    if cache is not None:
        digest = sha256(repr(sorted(set(background))).encode()).digest()
        key = ("ora-v2", ref.aspect, ref.release, ref.revision, digest)
        pack = cache.get(key)
    if pack is None:
        pack = _background(ref, background)
    positions = {ref.gene_ids[i]: int(i) for i in np.flatnonzero(pack.mask)}
    population = len(positions)
    queries = {}
    missing = {}
    for label, symbols in groups.items():
        members = _members(ref, symbols, positions)
        if 0 < len(members) < population:
            # Sorted column indices are an exact compact key within this reference.
            columns = np.array(sorted(members), dtype=np.int32).tobytes()
            queries[label] = columns, members
            if columns not in pack.tests:
                missing[columns] = None
        elif exclusions is not None:
            exclusions[ref.aspect, label] = (0, 0)
    if missing:
        _raw_tests(ref, pack, list(missing))

    frames = []
    for label, (columns, members) in queries.items():
        tests = pack.tests[columns]
        family = _family(tests, pack.sizes, minimum, max_size, method)
        if exclusions is not None:
            exclusions[ref.aspect, label] = (family.below, family.above)
        if family is not tests.family:
            pack.tests[columns] = tests._replace(family=family)
        pack.tests.move_to_end(columns)
        rows = tests.rows[family.selected]
        if not rows.size:
            continue
        count = tests.counts[family.selected]
        sizes = pack.sizes[rows]
        hits = _overlap(ref, rows, np.frombuffer(columns, np.int32), members)
        frame = pd.DataFrame({
            "Cluster": label, "Ontology": ref.aspect, "ID": [ref.term_ids[i] for i in rows],
            "Description": [ref.names[i] for i in rows],
            "Count": count, "n": len(members), "M": sizes, "N": population,
            "GeneRatio": count / len(members), "BgRatio": sizes / population,
            "pvalue": tests.p[family.selected], "p.adjust": family.adjusted,
            "qvalue": family.q, "q_filter_applied": bool(np.isfinite(family.q).all()),
        })
        if overlaps is None:
            frame = with_overlaps(frame, (hits,))
        else:
            overlaps.append(hits)
        frames.append(frame)
    if cache is not None:
        cache.put(key, pack)
    if not frames:
        return pd.DataFrame({name: pd.Series(dtype=dtype) for name, dtype in _TYPES.items()})
    return pd.concat(frames, ignore_index=True) if len(frames) > 1 else frames[0]


def filter_results(df: pd.DataFrame, p_cutoff: float, q_cutoff: float) -> pd.DataFrame:
    """Flag every tested row. Families with undefined pi0 use both p criteria only."""
    if not 0 <= p_cutoff <= 1 or not 0 <= q_cutoff <= 1:
        raise ValueError("Choose p and q cutoffs between 0 and 1.")
    passed = (
        (df["pvalue"] <= p_cutoff) & (df["p.adjust"] <= p_cutoff)
        & (~df["q_filter_applied"] | (df["qvalue"] <= q_cutoff))
    )
    return df.assign(passes_filters=passed)
