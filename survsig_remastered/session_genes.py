"""Portable, resolved gene lists. Loading a session never fits a Finder model."""

from __future__ import annotations

import re
from numbers import Integral

import pandas as pd
import streamlit as st

from .gene_import import MAX_GENES
from .gene_input import (
    _INPUT_MODE, _MANUAL, _PASTE, _SIDEBAR_TEXT, GeneSelection, _clear_list, selection_from_mapping,
)
from .gene_mapping import _COLUMNS, MappingResult
from .gene_subset import clear_gene_subset
from .results_export import CsvResult

_STATE = "_restored_genes"
_ORIGINS = {"manual": "typed list", "upload": "uploaded list", "demo": "NE50 demo", "finder": "Gene Set Finder"}
_SOURCES = {"manual": ("Manual",), "upload": ("Upload", "Manual"), "demo": ("Demo",), "finder": ("Finder",)}
_FINDER_TEXT = ("Reference", "Method", "Clinical detail")
_PLAIN = re.compile(r"[\w(][\w ./&():@#+,%'·–-]*|-[0-9]+")


def _plain(value):
    """Names reach CSV, hover text and cluster selectors. Accept plain labels only."""
    return (isinstance(value, str) and 0 < len(value) <= 256 and value == value.strip()
            and "://" not in value and _PLAIN.fullmatch(value) is not None)


def _validate_finder(info):
    if (not isinstance(info, dict) or set(info) - {*_FINDER_TEXT, "Ranking samples"}
            or not {"Reference", "Method"} <= info.keys()
            or any(not _plain(info[key]) for key in _FINDER_TEXT if key in info)
            or type(info.get("Ranking samples")) is not int or not 0 <= info["Ranking samples"] < 2**31):
        raise ValueError("Invalid Finder provenance in the session.")


def _finder_info(settings):
    if settings is None or settings.empty or "Ranking samples" not in settings:
        raise ValueError("The applied Finder settings are unavailable. Apply the selection again.")
    row = settings.iloc[0]
    count = row["Ranking samples"]
    if not isinstance(count, Integral) or isinstance(count, bool):
        raise ValueError("Invalid Finder ranking sample count.")
    info = {name: row[name] for name in _FINDER_TEXT if name in row}
    info["Ranking samples"] = int(count)
    return info


def save_issue(selection: GeneSelection, finder_settings=None) -> str | None:
    """Preflight names before offering deferred downloads. Avoid scanning every repeated input row."""
    if selection.selected is None or selection.selected.empty:
        return "Select at least one measured gene before saving."
    symbols = set(selection.selected.index)
    aliases = (name for name, gene in selection.mapping.resolved.items() if gene in symbols and name != gene)
    if (not 1 <= len(symbols) <= MAX_GENES or len(symbols) != len(selection.selected)
            or not all(map(_plain, symbols)) or not all(map(_plain, aliases))):
        return f"Sessions require up to {MAX_GENES:,} distinct genes with plain-text names and aliases."
    if selection.groups is not None and not all(map(_plain, selection.groups.unique())):
        return "Use plain-text cluster labels of up to 256 characters to save a session."
    report = selection.mapping.report
    if not report.empty and report.Source.iat[0] == "Finder":
        try:
            _validate_finder(_finder_info(finder_settings))
        except ValueError as exc:
            return str(exc)
    return None


def capture(selection: GeneSelection | None, gene_source: str, finder_settings=None) -> dict | None:
    """Called from a deferred download. No widgets, matrix copies or session access."""
    if selection is None or selection.selected is None or selection.selected.empty:
        return None
    genes = selection.selected.index.tolist()
    groups = {} if selection.groups is None else selection.groups.reindex(genes).to_dict()
    report = selection.mapping.report
    # Keep one approved decision per input name in its original order, including
    # aliases of the same symbol. Unselected rows and the raw file stay private.
    used = report.loc[report.Status.isin(("Selected", "Duplicate")) & report.Symbol.isin(genes)]
    used = used.drop_duplicates("Name")
    sources = set(used.Source)
    if sources == {"Finder"}:
        gene_source = "finder"
    elif sources == {"Demo"}:
        gene_source = "demo"
    elif "Upload" in sources:
        gene_source = "upload"
    content = {"source": gene_source, "genes": genes, "groups": groups}
    if gene_source == "finder":
        content["finder"] = _finder_info(finder_settings)
    else:
        positions = {gene: pos for pos, gene in enumerate(genes)}
        content["mapping"] = [
            [positions[symbol], source, int(number), raw if _plain(raw) and raw.upper() == name else name, original]
            for source, number, raw, name, original, _, symbol, _, _ in used.itertuples(index=False, name=None)
        ]
    validate(content)
    return content


def validate(payload: dict) -> None:
    """Check all user-provided data before changing widgets or current results."""
    if not isinstance(payload, dict) or not isinstance(payload.get("source"), str) or payload["source"] not in _ORIGINS:
        raise ValueError("Unknown gene source in the session.")
    source = payload["source"]
    extra = "finder" if source == "finder" else "mapping"
    if set(payload) != {"source", "genes", "groups", extra}:
        raise ValueError("Invalid gene list fields in the session.")
    genes, groups = payload["genes"], payload["groups"]
    if (not isinstance(genes, list) or not 1 <= len(genes) <= MAX_GENES
            or not all(_plain(g) for g in genes) or len(set(genes)) != len(genes)):
        raise ValueError(f"Sessions require 1 to {MAX_GENES:,} distinct, plain-text gene symbols.")
    if not isinstance(groups, dict) or (groups and (
        source not in ("upload", "demo") or set(groups) != set(genes) or not all(map(_plain, groups.values()))
    )):
        raise ValueError("Each gene must have one valid uploaded cluster label.")
    if source == "finder":
        _validate_finder(payload["finder"])
        return
    rows = payload["mapping"]
    if not isinstance(rows, list) or not len(genes) <= len(rows) <= MAX_GENES:
        raise ValueError("Invalid number of approved mappings in the session.")
    names, positions = set(), set()
    for row in rows:
        if not isinstance(row, list) or len(row) != 5:
            raise ValueError("Invalid gene mapping record in the session.")
        position, origin, number, name, original = row
        if (type(position) is not int or not 0 <= position < len(genes)
                or origin not in _SOURCES[source] or type(number) is not int or not 1 <= number < 2**31
                or not _plain(name) or name.upper() in names
                or not isinstance(original, str) or (original and not _plain(original))
                or original.upper() != groups.get(genes[position], "")):
            raise ValueError("An approved gene mapping or group label is invalid.")
        names.add(name.upper())
        positions.add(position)
    if len(positions) != len(genes):
        raise ValueError("A selected gene has no matching input record.")


def _mapping(payload: dict) -> MappingResult:
    genes, groups = payload["genes"], payload["groups"]
    if payload["source"] == "finder":
        from .gene_mapping import exact_finder_result

        index = pd.Index(genes)
        return exact_finder_result(index, index)
    rows, resolved, seen = [], {}, set()
    for position, source, number, raw, original in payload["mapping"]:
        symbol = genes[position]
        name = raw.upper()
        resolved[name] = symbol
        rows.append((source, number, raw, name, original, groups.get(symbol, ""), symbol,
                     "Exact" if name == symbol else "Corrected", "Duplicate" if symbol in seen else "Selected"))
        seen.add(symbol)
    report = pd.DataFrame(rows, columns=_COLUMNS)
    return MappingResult(report, resolved, groups, {}, {}, (), ())


def restore(payload: dict) -> None:
    """Install a frozen list before drawing the input widgets."""
    validate(payload)
    mapping = _mapping(payload)
    st.session_state[_INPUT_MODE] = "Upload"
    _clear_list()
    st.session_state[_STATE] = (payload, mapping)


def _release(*, edit=False):
    payload, _ = st.session_state.pop(_STATE)
    if edit:
        st.session_state[_INPUT_MODE] = _PASTE
        st.session_state[_SIDEBAR_TEXT] = st.session_state[_MANUAL] = "\n".join(payload["genes"])
    else:
        clear_gene_subset()


def restored_selection(data, paths, exports, *, visible: bool) -> GeneSelection | None:
    """Match saved symbols literally, reusing the normal session-owned expression slice."""
    payload, mapping = st.session_state[_STATE]
    if len(payload["genes"]) > MAX_GENES or len(payload.get("mapping", [])) > MAX_GENES:
        st.sidebar.warning(f"The restored gene list exceeds the current limit of {MAX_GENES:,}. "
                           "Edit the list or clear it to continue.")
        _restored_actions()
        return None
    selection = selection_from_mapping(data.expression, mapping, paths, exports, cache_token=data.cache_token)
    count = len(selection.selected) if selection.selected is not None else 0
    total = len(payload["genes"])
    if "finder" in payload:
        # Statistics uses this provenance to flag tests of a Finder outcome as exploratory.
        info = {**payload["finder"], "Restored list": True, "Transferred": count}
        exports["finder_settings.csv"] = CsvResult(pd.DataFrame([info]), index=False)

    st.sidebar.caption(f"Restored {_ORIGINS[payload['source']]} · {count:,} of {total:,} genes")
    if count != total:
        st.sidebar.warning("Some saved genes are unavailable for this selection. Check Genes Handling.")
    _restored_actions()
    if visible:
        st.caption("This session uses the approved gene symbols from the saved list. "
                   "Edit as text starts a new list without saved group labels or mapping history.")
    return selection


def _restored_actions():
    with st.sidebar.container(horizontal=True):
        st.button("Edit as text", key="session_genes_edit", on_click=_release, kwargs={"edit": True},
                  help="Copy the approved symbols into My list. This drops saved labels and mapping history.")
        st.button("Clear", key="session_genes_clear", on_click=_release)
