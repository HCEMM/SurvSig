"""A single, session-owned GMT file and its current sparse index."""

from __future__ import annotations

from dataclasses import dataclass, field
from hashlib import sha256
from time import monotonic

from .cache_policy import ML_CACHE_TTL_SECONDS
from .ontology_gmt import parse_gmt
from .ontology_reference import Reference, membership_index, symbol_map


@dataclass(eq=False)
class CustomGMT:
    name: str
    content: bytes = field(repr=False)
    digest: str = field(init=False)
    _ref: Reference | None = field(init=False, default=None, repr=False)
    _created: float = field(init=False, default=0.0)

    def __post_init__(self):
        self.digest = sha256(self.content).hexdigest()

    def _identity(self, id_type, hgnc):
        return sha256(f"gmt-v1/{self.digest}/{id_type}/{hgnc}".encode()).hexdigest()

    def revision(self, id_type):
        """Validate hidden exports without indexing the file or starting a run."""
        return self._identity(id_type, symbol_map()[0])

    def load(self, id_type: str) -> Reference:
        hgnc, symbols = symbol_map()
        revision = self._identity(id_type, hgnc)
        if (self._ref is not None and self._ref.revision == revision
                and monotonic() - self._created < ML_CACHE_TTL_SECONDS):
            return self._ref
        self._ref = None
        parsed = parse_gmt(self.content, symbols, id_type=id_type)
        terms = tuple(sorted(parsed.members))
        genes, matrix = membership_index(terms, parsed.members)
        for array in (matrix.data, matrix.indices, matrix.indptr):
            array.flags.writeable = False
        counts = parsed.counts
        metadata = (
            ("GMT_SHA256", self.digest), ("GMT_ID_type", id_type), ("HGNC_index_SHA256", hgnc),
            ("InputSets", counts["input_sets"]), ("GeneSets", len(terms)), ("EmptySets", counts["empty_sets"]),
            ("MappedEntries", counts["mapped"]), ("UnmappedEntries", counts["unmapped"]),
            ("DuplicatePairs", counts["duplicate_pairs"]),
        )
        self._ref = Reference("CUSTOM", revision, f"Custom GMT · {self.digest[:12]}", symbols, genes,
                              terms, tuple(parsed.names[t] for t in terms), matrix, metadata)
        self._created = monotonic()
        return self._ref
