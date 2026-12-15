"""Shared list controls and data handoff for Genes Handling and Finder."""

from dataclasses import dataclass
from hashlib import sha256
from pathlib import Path
from pickle import dumps
from time import monotonic

import pandas as pd
import streamlit as st

from .cache_policy import ML_CACHE_TTL_SECONDS
from .gene_import import (
    GENE_LIST_FILE_TYPES,
    MAX_GENE_ENTRIES,
    MAX_GENE_UPLOAD_BYTES,
    MAX_GENE_UPLOAD_MB,
    MAX_GENES,
    _source as retain_gene_upload,
    clear_gene_upload,
    combine_gene_names,
    group_columns,
    load_gene_upload,
    read_gene_list,
)
from .gene_mapping import MappingResult, clear_mapping, group_options, map_input
from .gene_subset import cached_gene_subset, clear_gene_subset
from .help_view import TABS_KEY
from .large_data import gene_limit, gene_limit_message
from .results_export import CsvResult

__all__ = [
    "GENE_LIST_FILE_TYPES",
    "MAX_GENES",
    "MAX_GENE_UPLOAD_BYTES",
    "MAX_GENE_UPLOAD_MB",
    "GeneSelection",
    "combine_gene_names",
    "group_columns",
    "read_gene_list",
    "render_gene_input",
    "select_input",
    "selection_from_mapping",
]

_MANUAL = "gl_maker_feature"
_SIDEBAR_TEXT = "sidebar_gene_text"
_INPUT_MODE = "gene_input_mode"
_PASTE = "Type or paste"
_TEXT_HINT = "ASCL1, INSM1, TP53, RB1"


@dataclass(frozen=True)
class GeneSelection:
    """Raw mapping and active cohort slice, independent of clustering eligibility."""

    mapping: MappingResult
    selected: pd.DataFrame | None
    groups: pd.Series | None = None

    def measured_report(self):
        """Report mapping and availability for the current sample selection."""
        report = self.mapping.report.copy()
        measured = self.selected.index if self.selected is not None else []
        unavailable = (report.Status == "Selected") & ~report.Symbol.isin(measured)
        report.loc[unavailable, "Status"] = "No measured expression"
        return report


def _uploader_key(slot):
    base = "maker_uploader" if slot == "finder-candidates" else "gene_uploader"
    return base + ":reset" if st.session_state.get(f"_upload_reset:{slot}") else base


def _reset_uploader(slot):
    # Deleting the server value leaves the old file chip in a mounted uploader.
    # Alternate two widget keys so an explicit clear also resets the browser.
    if st.session_state.pop(_uploader_key(slot), None) is not None:
        key = f"_upload_reset:{slot}"
        st.session_state[key] = not st.session_state.get(key, False)
    clear_gene_upload(slot)


def _upload_changed(slot, widget):
    uploaded = st.session_state.get(widget)
    if uploaded is None:
        clear_gene_upload(slot)
        clear_mapping(slot)
        st.session_state.pop(f"_groups:{slot}", None)
    elif slot == "finder-candidates":
        # A simultaneous tab switch can skip the uploader for the entire next run.
        try:
            retain_gene_upload(uploaded, slot)
        except ValueError as error:
            st.error(str(error))


def _clear_list():
    # An explicit value also resets already mounted text areas in the browser.
    st.session_state[_MANUAL] = ""
    st.session_state[_SIDEBAR_TEXT] = ""
    for key in ("_choices:active", "_draft:active"):
        st.session_state.pop(key, None)
    if st.session_state.get(_INPUT_MODE) != _PASTE:
        for key in ("_groups:active", "remastered_uploaded_clusters",
                    "cluster_multi", "user_select_clust"):
            st.session_state.pop(key, None)
        _reset_uploader("active")
    clear_mapping("active")
    clear_gene_subset()


def _edit_sidebar_text():
    # Only the main editor's text is passed to the mapper, even when its tab is hidden.
    st.session_state[_MANUAL] = st.session_state[_SIDEBAR_TEXT]


def _edit_main_text():
    if _INPUT_MODE in st.session_state and st.session_state[_MANUAL].strip():
        st.session_state[_INPUT_MODE] = _PASTE


def _my_list_mode(limit):
    mode = st.sidebar.radio("List input", ("Upload", _PASTE), key=_INPUT_MODE,
                            horizontal=True, label_visibility="collapsed", persist_state="page")
    if mode == _PASTE:
        # Mirror before creating the widget, including after a source switch or a clear.
        text = st.session_state.get(_MANUAL, "")
        if st.session_state.get(_SIDEBAR_TEXT, "") != text:
            st.session_state[_SIDEBAR_TEXT] = text
        st.sidebar.text_area(
            "Enter or paste genes", key=_SIDEBAR_TEXT, height=84, placeholder=_TEXT_HINT,
            on_change=_edit_sidebar_text,
            help=f"Select up to {limit:,} genes here or in Genes Handling. "
                 "Separate names with spaces, commas or line breaks.",
        )
        if "gene-import:active:source" in st.session_state:
            st.sidebar.caption("Using typed genes only. Your file is saved under Upload.")
    return mode


def _open_handling():
    st.session_state[TABS_KEY] = "Genes Handling"


def _handling_button():
    st.button("Open Genes Handling", icon=":material/arrow_forward:", key="open_gene_mapping",
              width="stretch", on_click=_open_handling)


def _mapping_notice(mapping, visible):
    """Point to real review controls, also when no genes were matched."""
    pending = sum(value is None for value in mapping.defaults.values())
    corrected = sum(name != gene for name, gene in mapping.resolved.items())
    unmatched = len(mapping.unknown) + len(mapping.missing)
    messages = []
    if pending:
        messages.append(f"{pending:,} pending decision{'s' if pending != 1 else ''}. Check **Mapping review**.")
    elif corrected:
        messages.append(f"{corrected:,} renamed gene{'s' if corrected != 1 else ''}. Check **Mapping review**.")
    if unmatched:
        messages.append(f"{unmatched:,} unmatched name{'s' if unmatched != 1 else ''}. See **Samples and exclusions**.")
    if not messages:
        return
    with st.sidebar.container(key="gene-mapping-notice"):
        notify = st.warning if pending else st.info
        notify(" ".join(messages))
        if not visible:
            _handling_button()


def _clear_candidates():
    slot = "finder-candidates"
    st.session_state["finder_pasted"] = ""
    for key in (f"_choices:{slot}", f"_draft:{slot}"):
        st.session_state.pop(key, None)
    _reset_uploader(slot)
    clear_mapping(slot)
    clear_gene_subset(slot)


def _group_fields(rows, slot, revision, visible, enabled):
    """Keep control values separate across files, demo and hidden tabs."""
    state_key = f"_groups:{slot}"
    previous = st.session_state.get(state_key)
    prefix = "" if slot == "active" else f"{slot}:"
    toggle, field_key, multi = (prefix + part for part in
                                 ("remastered_uploaded_clusters", "user_select_clust", "cluster_multi"))
    if previous != revision:
        for key in (toggle, field_key, multi):
            st.session_state.pop(key, None)
        st.session_state[state_key] = revision
    if rows is None or rows.shape[1] < 2:
        return None, None
    suggested = group_columns(rows)
    columns = list(rows.columns[1:])
    if enabled is None:
        enabled = st.session_state.get(toggle, slot == "demo")
        if visible:
            enabled = st.toggle("Use gene list with clusters", value=slot == "demo", key=toggle,
                                persist_state="page")
    if not enabled:
        return None, None
    default = suggested[0] if suggested else columns[0]
    field = st.session_state.get(field_key, default)
    if field not in columns:
        st.session_state.pop(field_key, None)
        field = default
    if visible:
        grid = st.grid(2, min_column_width=245, vertical_alignment="top")
        field = grid.cell().selectbox("Cluster column", columns, index=columns.index(default),
                                      key=field_key, persist_state="page")
    if st.session_state.get(f"_field:{slot}") != field:
        st.session_state.pop(multi, None)
        st.session_state[f"_field:{slot}"] = field
    if not visible:
        chosen = st.session_state.get(multi)
        return field, None if chosen is None else tuple(chosen)
    counts = group_options(rows, field, slot=slot)
    options = list(counts)
    panel = grid.cell()
    chosen = panel.multiselect("Input clusters", options, default=options, key=multi, persist_state="page")
    if counts:
        panel.caption(" · ".join(f"{name} ({counts[name]:,})" for name in chosen[:8])
                      + (f" · +{len(chosen) - 8} more" if len(chosen) > 8 else ""))
    if not chosen:
        st.info("Select at least one input cluster or switch off grouped input.")
    return field, tuple(chosen)


def _reports(mapping, paths, exports):
    corrected = pd.DataFrame(
        [(name, symbol) for name, symbol in mapping.resolved.items() if name != symbol],
        columns=["Input Gene", "Selected Symbol"],
    )
    for role, table in (
        ("not_dictionary_genes", pd.Series(mapping.unknown, dtype=str)),
        ("not_dataset_genes", pd.Series(mapping.missing, dtype=str)),
        ("corrected_genes", corrected),
    ):
        if not table.empty:
            exports[paths[role]] = CsvResult(table, index=False, header=table.ndim == 2)


def _remember_choice(slot, key, widget):
    current = st.session_state[f"_choices:{slot}"][1]
    if (choice := st.session_state[widget]) is not None:
        current[key] = choice


def _edit_one(mapping, slot, key, widget, *, batch):
    label = key.split(":", 1)[1]
    kind = "Cluster" if key.startswith("gene_conflict:") else "Cohort symbol"
    options = mapping.choices[key]
    draft = st.session_state[f"_draft:{slot}"]
    choice = draft.get(key, mapping.defaults[key]) if batch else mapping.defaults[key]
    if choice not in options:
        choice = None
    if st.session_state.get(widget) not in (None, *options):
        st.session_state.pop(widget, None)
    value = st.selectbox(
        f"{kind} for {label}", options, index=options.index(choice) if choice is not None else None,
        key=widget, placeholder="Choose a value",
        on_change=None if batch else _remember_choice, args=(slot, key, widget),
    )
    if batch and value is not None:
        draft[key] = value


@st.fragment
def _batch_choices(mapping, slot, keys):
    """Browse potentially thousands of corrections using one editor."""
    draft = st.session_state[f"_draft:{slot}"]
    if st.session_state.get(f"review:{slot}") not in keys:
        st.session_state.pop(f"review:{slot}", None)
    key = st.selectbox("Review gene", keys, key=f"review:{slot}",
                       format_func=lambda k: k.split(":", 1)[1] + (
                           " · cluster conflict" if k.startswith("gene_conflict:") else " · symbol"))
    _edit_one(mapping, slot, key, f"edit:{slot}:{key}", batch=True)
    changes = {k: v for k, v in draft.items() if k in mapping.choices and v in mapping.choices[k]
               and mapping.defaults[k] != v}
    if changes:
        st.caption(f"{len(changes):,} pending changes. Analyses still use the applied list.")
    if st.button("Apply corrections", key=f"apply:{slot}", disabled=not changes, type="primary"):
        st.session_state[f"_choices:{slot}"][1].update(changes)
        draft.clear()
        st.rerun()


def _review(mapping, slot, *, reset):
    pending = [key for key, current in mapping.defaults.items() if current is None]
    if pending:
        st.warning(f"{len(pending):,} unresolved names or cluster conflicts. "
                   "These genes are excluded until resolved in Mapping review.")
    if mapping.report.empty:
        return
    counts = mapping.report.Status.value_counts()
    skipped = sum(counts.get(k, 0) for k in ("Unknown name", "Absent from cohort", "Missing cluster", "Missing name"))
    if skipped:
        panel = "Candidate mapping" if slot == "finder-candidates" else "Samples and exclusions"
        st.info(f"{skipped:,} entries lack a match or a required cluster. See {panel}.")
    grouped = mapping.report[["Input cluster", "Original cluster"]].drop_duplicates()
    if grouped["Input cluster"].duplicated().any():
        st.info("Cluster labels differing only in letter case are combined. Original labels are in the report.")
    choices = mapping.choices
    if not choices:
        return
    keys = sorted(choices, key=lambda k: mapping.defaults[k] is not None)
    with st.expander(f"Mapping review · {len(keys):,} editable", expanded=bool(pending)):
        if len(keys) <= 2:
            for key in keys:
                widget = key if slot == "active" else f"{slot}:{key}"
                if reset or st.session_state.get(widget) != mapping.defaults[key]:
                    st.session_state.pop(widget, None)
                _edit_one(mapping, slot, key, widget, batch=False)
        else:
            _batch_choices(mapping, slot, keys)


def _catalogue_digest(slot, genes, token):
    """Keep at most one immutable, versioned gene axis per input slot."""
    key = f"_gene_axis:{slot}"
    saved = st.session_state.get(key)
    if (token and saved is not None and saved[0] == token and saved[1] is genes
            and monotonic() - saved[2] < ML_CACHE_TTL_SECONDS):
        return saved[3]
    digest = sha256(dumps(genes, protocol=5)).digest()
    if token:
        st.session_state[key] = (token, genes, monotonic(), digest)
    else:
        st.session_state.pop(key, None)
    return digest


def render_gene_input(
    expression: pd.DataFrame, upload: pd.DataFrame | None, grouped: bool | None,
    paths: dict[str, str], exports: dict[str, CsvResult], *,
    allow_manual: bool = True, cache_token: str | None = None, cache_slot: str = "active",
    visible: bool = True, revision: str = "", preview: bool = True,
) -> GeneSelection:
    """Resolve the current input even on a hidden tab, without rendering its widgets."""
    slot = cache_slot
    field, chosen = _group_fields(upload, slot, revision, visible, grouped) if upload is not None else (None, None)
    finder = slot == "finder-candidates"
    manual_key = "finder_pasted" if finder else _MANUAL
    manual = st.session_state.get(manual_key, "") if allow_manual else ""
    if visible and allow_manual:
        limit = gene_limit(expression.shape[1])
        if field is None:
            hint = ("Pasted names and uploaded candidates are combined." if finder
                    else f"Select up to {limit:,} genes.")
            manual = st.text_area(
                "Paste candidate genes" if finder else ("Add genes" if upload is not None else "Enter or paste genes"),
                key=manual_key, persist_state="page", height=110,
                placeholder=_TEXT_HINT, on_change=_edit_main_text if not finder and upload is None else None,
                help=f"{hint} Separate names with spaces, commas or line breaks.",
            )
        elif manual:
            st.caption("Pasted genes are saved and will be included when grouped input is off.")
        if manual or upload is not None:
            st.button("Clear candidates" if finder else "Clear gene list", type="tertiary",
                      icon=":material/delete_outline:", on_click=_clear_candidates if finder else _clear_list)
        elif finder:
            st.info("Upload a candidate list or paste gene names above.")
        else:
            st.info(f"Enter or upload up to {limit:,} genes, start the demo or use Gene Set Finder.")
    if field is not None:
        manual = ""
    scope = (revision, sha256(manual.encode()).digest(), field, cache_token,
             _catalogue_digest(slot, expression.index, cache_token))
    key = f"_choices:{slot}"
    previous = st.session_state.get(key)
    reset = previous is None or previous[0] != scope
    if reset:
        st.session_state[key] = (scope, {})
    if reset or st.session_state.get(f"_draft_groups:{slot}") != chosen:
        # A draft belongs to this input and these groups. Previously applied
        # decisions are revalidated against the available mapping options.
        editor = st.session_state.pop(f"review:{slot}", None)
        if editor is not None:
            st.session_state.pop(f"edit:{slot}:{editor}", None)
        st.session_state[f"_draft:{slot}"] = {}
        st.session_state[f"_draft_groups:{slot}"] = chosen
    mapping = map_input(upload, manual, expression.index, cluster_field=field, chosen_groups=chosen,
                        slot=slot, decisions=st.session_state[key][1],
                        input_scope=scope if revision or upload is None else None)
    if visible:
        _review(mapping, slot, reset=reset)
    result = selection_from_mapping(expression, mapping, paths, exports, cache_token=cache_token, finder=finder)
    if visible and result.selected is None and mapping.resolved:
        st.warning("No selected genes have measurements in these samples.")
    if visible and preview and result.selected is not None:
        st.dataframe(pd.DataFrame({"Gene": result.selected.index}), hide_index=True)
    return result


def selection_from_mapping(expression, mapping, paths, exports, *, cache_token, finder=False) -> GeneSelection:
    """Apply the same measured-gene filter and exports to new and restored lists."""
    target = "finder-candidates" if finder else "active"
    if not finder:
        # Aliases share one matrix row. Count the final selection, even on a cache hit.
        count = len(set(mapping.resolved.values()))
        if count > gene_limit(expression.shape[1]):
            clear_gene_subset(target)
            raise ValueError(gene_limit_message(expression.shape[1], count))
        _reports(mapping, paths, exports)
    selected = None
    groups = None
    if mapping.resolved:
        selected = cached_gene_subset(
            expression, mapping.resolved.values(), token=cache_token, complete=False, slot=target,
            directory=Path(paths["uploaded_gene_clusters"]).parent,
        )
        if selected.empty:
            selected = None
        elif mapping.clusters:
            groups = pd.Series(mapping.clusters, name="Cluster").reindex(selected.index.rename("Samples"))
            exports[paths["uploaded_gene_clusters"]] = CsvResult(groups.reset_index(), index=False)
    if selected is None:
        clear_gene_subset(target)
    return GeneSelection(mapping, selected, groups)


def select_input(data, paths, exports, *, slot, visible):
    demo = slot == "demo"
    finder = slot == "finder-candidates"
    limit = gene_limit(data.expression.shape[1])
    typing = slot == "active" and _my_list_mode(limit) == _PASTE
    uploaded = None
    if not demo and not typing and (not finder or visible):
        widget = _uploader_key(slot)
        panel = st if finder else st.sidebar
        if finder:
            hint = (f"Use up to {MAX_GENE_ENTRIES:,} entries including repeats across the file and pasted names. "
                    "The transfer limit applies after ranking.")
        else:
            hint = (f"Select up to {limit:,} genes across the file and typed input. "
                    f"Files and typed lists can contain up to {MAX_GENES:,} distinct names in total.")
        uploaded = panel.file_uploader(
            "Upload a gene list for Finder" if finder else "Upload your gene list",
            type=GENE_LIST_FILE_TYPES, key=widget, max_upload_size=MAX_GENE_UPLOAD_MB,
            help=hint,
            on_change=_upload_changed, args=(slot, widget),
        )
    try:
        rows, revision = (None, "") if typing else load_gene_upload(uploaded, slot=slot, visible=visible, demo=demo)
        result = render_gene_input(
            data.expression, rows, False if finder else None, paths, exports, allow_manual=slot == "active" or finder,
            cache_slot=slot, cache_token=data.cache_token, revision=revision, visible=visible, preview=False,
        )
    except ValueError as error:
        # The tab-level handler is invisible when editing from another analysis.
        if slot == "active" and not visible:
            with st.sidebar.container(key="gene-mapping-notice"):
                st.error(str(error))
                _handling_button()
        raise
    if slot == "active":
        if not visible and uploaded is None and rows is not None:
            st.sidebar.caption("Using your saved file. Open **Genes Handling** to review or remove it.")
        if not typing and st.session_state.get(_MANUAL, "").strip():
            if rows is not None and st.session_state.get("remastered_uploaded_clusters"):
                st.sidebar.caption("Typed genes are saved but excluded from grouped input.")
            else:
                st.sidebar.caption("Typed genes are included. Edit them in Genes Handling.")
        _mapping_notice(result.mapping, visible)
    return result
