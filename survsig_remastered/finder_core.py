"""Shared Finder inputs and compact results. Numerical cache entries are session-local."""

from __future__ import annotations

from collections import OrderedDict
from dataclasses import dataclass, field, replace
from hashlib import sha256
from pickle import dumps, loads
from time import monotonic

import numpy as np
import pandas as pd

from .cache_policy import ML_CACHE_TTL_SECONDS

CONTINUOUS = "ANOVA F · continuous"
BINNED = "ANOVA F · binned"
KRUSKAL = "Kruskal–Wallis"
MANN = "Mann–Whitney U"
SD = "Standard Deviation"
MAD = "Median Absolute Deviation"
ANN = "Artificial Neural Network"
# Original menu names and their fitted model and training-set selector.
CLASSIFIERS = {
    "Nearest Centroid": ("Nearest Centroid", CONTINUOUS),
    ANN: ("ANN", CONTINUOUS),
    "Naive Bayes": ("Categorical Naive Bayes", BINNED),
}
CLINICAL = (KRUSKAL, ANN, "Nearest Centroid", "Naive Bayes", MANN, CONTINUOUS, BINNED)
APPLIED_REPORT = "finder-report"
ELBOW = "Automatic (Elbow)"


@dataclass(frozen=True)
class FinderOptions:
    method: str = "SVD"
    legacy: bool = False
    seed: int = 42
    count: int | None = None  # None selects the default for rank tests
    components: int = 1
    ranking: str = "Max Absolute"
    percentile: float | None = None  # None disables the variance filter
    variance_source: str = "Active cohort"  # or "Reference cohort"
    field: str = ""
    groups: tuple[str, ...] = ()
    top: int | None = None  # None for all genes before rank tests
    correction: str = "fdr_bh"
    alpha: float = 0.05
    direction: str = "Both"  # or "Higher in A", "Higher in B"
    balance: bool = False
    balance_top: int = 5000
    balance_components: int | None = 2
    representative: str = "Centroid"
    distance: str = "Euclidean"
    keep_genes: int | None = None
    elbow: bool = False

    @property
    def clinical(self):
        return self.method in CLINICAL

    @property
    def classifier(self):
        return CLASSIFIERS[self.method][0] if self.method in CLASSIFIERS else None

    @property
    def available_models(self):
        return tuple(model for method, (model, ranking) in CLASSIFIERS.items() if self.method in (method, ranking))

    @property
    def f_ranking(self):
        if self.method in CLASSIFIERS:
            return CLASSIFIERS[self.method][1]
        return self.method if self.method in (CONTINUOUS, BINNED) else None


def score_selection(scores: np.ndarray, options: FinderOptions, max_genes: int, manual_k: int) -> dict:
    """Suggest K on the entire descending ranking, then apply the active matrix budget."""
    from .elbow import finder_k

    suggested = finder_k(scores)
    allowed = suggested
    if suggested is not None and suggested > max_genes:
        # If the budget falls inside a tie, keep only the complete higher score blocks.
        allowed = int(np.count_nonzero(scores[:max_genes] > scores[max_genes]))
    if options.elbow:
        if suggested is None:
            raise ValueError("No clear elbow detected. Choose Manual and set Top genes (K).")
        if not allowed:
            raise ValueError(f"The elbow is at rank {suggested:,}. The limit of {max_genes:,} genes would "
                             "split the top tied scores. Choose Manual or narrow the active cohort.")
        k = allowed
    else:
        k = min(manual_k, max_genes, len(scores))
    return {
        "Gene number selection": ELBOW if options.elbow else "Manual",
        "Suggested K": suggested, "Transfer limit": max_genes, "Elbow K within limit": allowed, "Applied K": k,
    }


@dataclass(frozen=True)
class FinderResult:
    # Plain columns Gene, Rank, Score, N, Selected (bool), Reason (string).
    # Rank tests add P, Adjusted P, Significant, and Difference for two groups.
    # Projection preserves Selected as Reference selected, replaces Selected
    # with final membership and adds Available (bool) and Active order (1-based).
    table: pd.DataFrame
    genes: pd.Index  # chosen genes, active cohort order after projection
    samples: pd.Index  # reference samples actually ranked / tested (F training set)
    counts: pd.DataFrame = field(default_factory=lambda: pd.DataFrame(columns=["Stage", "Count"]))
    details: dict = field(default_factory=dict)  # additional scalar settings
    warnings: tuple[str, ...] = ()
    held_out: pd.Index | None = None  # exact test IDs after optional filtering and balancing


def fingerprint(*items) -> bytes:
    return sha256(dumps(items, protocol=5)).digest()


def cohort_key(data) -> bytes:
    """Versioned expression identity, independent of the selected survival endpoint."""
    frame = data.expression
    axes = fingerprint("finder-v1", data.cohort, data.cache_token, tuple(frame.index), tuple(frame.columns))
    if data.cache_token:
        return axes
    # Unversioned inputs cannot safely rely on axes alone. Read every value,
    # including non-finite data, without creating a full contiguous copy.
    digest = sha256(axes)
    for start in range(0, len(frame), 128):
        chunk = frame.iloc[start:start + 128].to_numpy(copy=False)
        digest.update(chunk.dtype.str.encode())
        if chunk.dtype.hasobject:
            digest.update(dumps(chunk, protocol=5))
        else:
            digest.update(np.ascontiguousarray(chunk).view(np.uint8))
    return digest.digest()


class FinderCache:
    """Session-owned byte-limited LRU. The applied report shares this budget."""

    def __init__(self, *, max_bytes=64 * 1024**2, max_entries=16):
        self.max_bytes = max_bytes
        self.max_entries = max_entries
        self.size = 0
        self._entries = OrderedDict()

    def discard(self, key):
        record = self._entries.pop(key, None)
        if record is not None:
            self.size -= len(record[1]) + len(record[2])

    def prune(self):
        cutoff = monotonic() - ML_CACHE_TTL_SECONDS
        for key in [key for key, entry in self._entries.items() if entry[0] <= cutoff]:
            self.discard(key)

    def get(self, key, *, defer_ranking=False):
        self.prune()
        if key is None or key not in self._entries:
            return None
        self._entries.move_to_end(key)
        _, payload, ranking = self._entries[key]
        value = loads(payload)
        if not ranking:
            return value
        if defer_ranking:
            return replace(value, packed_ranking=ranking)
        return replace(value, result=replace(value.result, table=loads(ranking)))

    def store(self, key, value):
        self.prune()
        self.discard(key)
        if key is None or value is None or self.max_entries <= 0:
            return False
        # Split the bulky ranking from the small applied list. Both blobs
        # share one LRU entry, one expiry and the same session byte budget.
        ranking = b""
        if key == APPLIED_REPORT and not value.result.table.empty:
            ranking = dumps(value.result.table, protocol=5)
            value = replace(value, result=replace(value.result, table=pd.DataFrame()))
        packed = dumps(value, protocol=5)
        size = len(packed) + len(ranking)
        if size > self.max_bytes:
            return False
        while self._entries and (len(self._entries) >= self.max_entries or self.size + size > self.max_bytes):
            self.discard(next(iter(self._entries)))
        self._entries[key] = monotonic(), packed, ranking
        self.size += size
        return True

    def get_or_compute(self, key, fn):
        if key is None:
            return fn()
        value = self.get(key)
        if value is None:
            value = fn()
            self.store(key, value)
        return value
