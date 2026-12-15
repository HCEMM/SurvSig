"""Cohort-aware gene mapping with a complete, source-ordered decision report."""

from collections import defaultdict
from csv import reader
from dataclasses import dataclass, replace
from functools import lru_cache
from hashlib import sha256
from io import StringIO
from numbers import Integral
from pathlib import Path
from pickle import dumps
from typing import NamedTuple

import pandas as pd
import streamlit as st
from streamlit.runtime.scriptrunner import get_script_run_ctx

from .gene_import import GENE_SEPARATORS, MAX_GENES, check_gene_entries, split_entries
from .numerical_cache import NumericalCache

_REMOVE = "Remove gene"
_COLUMNS = ["Source", "Row", "Input", "Name", "Original cluster", "Input cluster",
            "Symbol", "Mapping", "Status"]
_SOFT_MARKS = "_#@"
_HARD_SEPARATORS = {key: value for key, value in GENE_SEPARATORS.items() if chr(key) not in _SOFT_MARKS}


@dataclass(frozen=True)
class MappingResult:
    report: pd.DataFrame
    resolved: dict[str, str]
    clusters: dict[str, str]
    choices: dict[str, tuple[str, ...]]
    defaults: dict[str, str | None]
    unknown: tuple[str, ...]
    missing: tuple[str, ...]
    revision: bytes | None = None


class _Record(NamedTuple):
    source: str
    row: int
    original: str
    name: str
    label: str
    group: str


@lru_cache(maxsize=2)
def _read_gene_dictionary(path: Path, _signature: tuple[int, int, int]):
    approved = set()
    aliases = defaultdict(dict)
    previous = defaultdict(dict)
    with path.open(encoding="utf-8-sig", newline="") as source:
        rows = reader(source)
        fields = next(rows)
        symbol = fields.index("approved_symbol")
        historical_fields = [
            (i, field.startswith("previous_symbol_")) for i, field in enumerate(fields)
            if field.startswith(("previous_symbol_", "alias_symbol_"))
        ]
        for row in rows:
            if not row:
                continue
            gene = row[symbol].strip().upper()
            if not gene:
                continue
            approved.add(gene)
            for position, is_previous in historical_fields:
                if position < len(row) and (name := row[position].strip().upper()):
                    aliases[name][gene] = None
                    if is_previous:
                        previous[gene][name] = None
    return (
        frozenset(approved),
        {name: tuple(genes) for name, genes in aliases.items()},
        {gene: tuple(names) for gene, names in previous.items()},
    )


def _cache(slot):
    if get_script_run_ctx(suppress_warning=True) is None:
        return None
    key = f"_gene_mapping:{slot}"
    if key not in st.session_state:
        # NumericalCache applies the project TTL and returns independent snapshots.
        st.session_state[key] = NumericalCache(max_entries=3, max_bytes=4 * 1024**2)
    return st.session_state[key]


def clear_mapping(slot="active") -> None:
    st.session_state.pop(f"_gene_mapping:{slot}", None)


def _key(*values):
    return sha256(dumps(values, protocol=5)).digest()


def _dictionary_source():
    path = Path("source_data/approved_symbols_sep.txt").resolve()
    stat = path.stat()
    return path, (stat.st_mtime_ns, stat.st_ctime_ns, stat.st_size)


def _tokens(value, dictionary, used):
    # These three delimiters also occur in approved names such as GTF2H2C_2.
    if not any(mark in value for mark in _SOFT_MARKS):
        return split_entries(value.translate(GENE_SEPARATORS), used)
    approved, _, _ = _read_gene_dictionary(*dictionary)
    tokens = []
    for candidate in split_entries(value.translate(_HARD_SEPARATORS), used):
        if candidate.upper() in approved:
            tokens.append(candidate)
        else:
            tokens.extend(split_entries(candidate.translate(GENE_SEPARATORS), used + len(tokens)))
    return tokens


def _parse(upload, manual, cluster_field, slot, dictionary):
    records = []
    # Finder ranks candidates before the transfer limit is applied. The shared
    # entry limit still bounds the audit for files and pasted names together.
    seen = None if slot == "finder-candidates" else set()

    def add(source, row, value, label=""):
        tokens = _tokens(value, dictionary, len(records))
        if cluster_field is not None and len(tokens) > 1:
            raise ValueError(f"Use one gene per row in clustered uploads. Check row {row}.")
        if not tokens and source == "Manual":
            return
        check_gene_entries(len(records) + max(1, len(tokens)))
        for token in tokens or ("",):
            name = token.upper()
            if name and seen is not None:
                seen.add(name)
                if len(seen) > MAX_GENES:
                    raise ValueError(f"Select up to {MAX_GENES:,} distinct genes across all inputs.")
            original = value.strip() if len(tokens) <= 1 else token
            records.append(_Record(source, row, original, name, label, label.upper()))

    if upload is not None:
        source = {"demo": "Demo", "finder-candidates": "Finder candidates"}.get(slot, "Upload")
        groups = upload[cluster_field].fillna("").astype(str).str.strip() if cluster_field is not None else None
        for i, (index, value) in enumerate(upload.iloc[:, 0].fillna("").astype(str).items()):
            row = int(index) + 1 if isinstance(index, Integral) else i + 1
            add(source, row, value, groups.iat[i] if groups is not None else "")
    if cluster_field is None:
        for row, value in enumerate(StringIO(manual, newline=None), 1):
            add("Manual", row, value)
    return tuple(records)


def _records(upload, manual, cluster_field, slot, cache, dictionary):
    def parse():
        return _parse(upload, manual, cluster_field, slot, dictionary)

    if cache is None:
        return None, parse()
    fields = None if upload is None else (upload.index, upload.iloc[:, 0].array)
    labels = upload[cluster_field].array if cluster_field is not None else None
    key = _key("gene-input-v2", MAX_GENES, dictionary, slot, fields, labels, cluster_field,
               manual if cluster_field is None else "")
    return key, cache.fit(key, parse, "Reading gene names…")


def group_options(upload: pd.DataFrame, cluster_field: str, *, slot: str = "active") -> dict[str, int]:
    """Count distinct normalized input names without discarding cross-group repeats."""
    _, records = _records(upload, "", cluster_field, slot, _cache(slot), _dictionary_source())
    groups = defaultdict(set)
    for row in records:
        if row.group and row.name:
            groups[row.group].add(row.name)
    return {group: len(names) for group, names in groups.items()}


def _lookup(names, available, path, signature):
    """None denotes an unknown name, an empty tuple a known but absent gene."""
    approved, aliases, previous = _read_gene_dictionary(path, signature)
    matches = {}
    for name in names:
        if name in available:
            matches[name] = (name,)
        elif name in approved:
            matches[name] = tuple(old for old in previous.get(name, ()) if old in available)
        elif name in aliases:
            matches[name] = tuple(gene for gene in aliases[name] if gene in available)
        else:
            matches[name] = None
    return matches


def _apply(records, matches, omissions, decisions):
    choices, defaults, assignments = {}, {}, {}

    def decide(key, options, default=None):
        choices[key] = (*options, _REMOVE)
        choice = decisions.get(key)
        defaults[key] = choice if choice in choices[key] else default
        return defaults[key]

    for name, candidates in matches.items():
        if candidates is None:
            assignments[name] = ("", "Unknown", "Unknown name")
        elif not candidates:
            assignments[name] = ("", "Missing", "Absent from cohort")
        elif candidates == (name,):
            assignments[name] = (name, "Exact", "")
        else:
            selected = decide(f"gene_alias:{name}", candidates, candidates[0] if len(candidates) == 1 else None)
            if selected is None:
                assignments[name] = ("", "Ambiguous", "Ambiguous")
            elif selected == _REMOVE:
                assignments[name] = ("", "", "Removed")
            else:
                assignments[name] = (selected, "Corrected", "")

    # Resolve label collisions after alias choices, including repeated raw names.
    by_symbol = defaultdict(dict)
    for record, omitted in zip(records, omissions, strict=True):
        if record.group and not omitted:
            symbol = assignments[record.name][0]
            if symbol:
                by_symbol[symbol][record.group] = None
    conflicts = {
        symbol: decide(f"gene_conflict:{symbol}", groups)
        for symbol, groups in by_symbol.items() if len(groups) > 1
    }

    resolved, clusters, rows = {}, {}, []
    seen = set()
    for record, omitted in zip(records, omissions, strict=True):
        symbol, mapping, status = ("", "", omitted) if omitted else assignments[record.name]
        if symbol in conflicts:
            decision = conflicts[symbol]
            if decision is None:
                status = "Cluster conflict"
            elif decision == _REMOVE:
                status = "Removed"
            elif decision != record.group:
                status = "Other cluster chosen"
        if not status:
            status = "Duplicate" if symbol in seen else "Selected"
            seen.add(symbol)
            resolved[record.name] = symbol
            if record.group:
                clusters[symbol] = record.group
        rows.append((*record, symbol, mapping, status))
    return MappingResult(
        pd.DataFrame(rows, columns=_COLUMNS), resolved, clusters, choices, defaults,
        tuple(name for name, options in matches.items() if options is None),
        tuple(name for name, options in matches.items() if options == ()),
    )


def _omission(record, grouped, selected):
    if not record.name:
        return "Missing name"
    if grouped:
        if not record.group:
            return "Missing cluster"
        if selected is not None and record.group not in selected:
            return "Cluster not selected"
    return ""


def map_input(
    upload: pd.DataFrame | None, manual: str, available: pd.Index, *,
    cluster_field: str | None = None, chosen_groups: tuple[str, ...] | None = None,
    decisions: dict[str, str] | None = None, slot: str = "active",
    input_scope: tuple | None = None,
) -> MappingResult:
    """Apply active-group filtering before resolving and merging gene names."""
    if upload is None and not manual.strip():
        return _apply((), {}, (), {})
    cache = _cache(slot)
    dictionary = _dictionary_source()
    decisions = decisions or {}
    # The UI's verified source identity includes the parser options, chosen
    # worksheet and column, manual input, cohort version and exact gene axis.
    # A hit can bypass unpickling both the parsed records and alias options.
    result_key = None
    if cache is not None and input_scope is not None:
        result_key = _key("gene-report-v2", MAX_GENES, dictionary, slot, input_scope, chosen_groups, decisions)
        cached = cache.get(result_key)
        if cached is not None:
            return cached
    key, records = _records(upload, manual, cluster_field, slot, cache, dictionary)
    selected = None if chosen_groups is None else frozenset(chosen_groups)
    omissions = tuple(_omission(r, cluster_field is not None, selected) for r in records)
    names = tuple(dict.fromkeys(r.name for r, skip in zip(records, omissions, strict=True) if not skip))
    if not names:
        return _apply(records, {}, omissions, {})
    if cache is None:
        return _apply(records, _lookup(names, available, *dictionary), omissions, decisions)

    lookup_key = _key("gene-options-v1", names, available if input_scope is None else input_scope[-1], dictionary)
    if result_key is None:
        result_key = _key("gene-report-v1", key, lookup_key, chosen_groups, decisions)
    matches = cache.fit(lookup_key, lambda: _lookup(names, available, *dictionary), "Checking gene names…")
    return cache.fit(result_key, lambda: replace(_apply(records, matches, omissions, decisions), revision=result_key),
                     "Reviewing gene names…")


def exact_finder_result(genes: pd.Index, available: pd.Index) -> MappingResult:
    """Finder output is already measured. Never reinterpret it through aliases."""
    records = tuple(_Record("Finder", i, gene, gene, "", "") for i, gene in enumerate(genes, 1))
    matches = {gene: (gene,) if gene in available else () for gene in genes}
    return _apply(records, matches, ("",) * len(records), {})
