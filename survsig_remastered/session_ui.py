"""Save an applied selection and restore only a validated, user-confirmed snapshot."""

import re
from dataclasses import replace
from functools import partial
from time import monotonic

import streamlit as st

from .cache_policy import ML_CACHE_TTL_SECONDS
from .cohort_cache import cohort_revision
from .help_view import TABS_KEY
from .session_data import capture_cohort, check_selection_size, cohort_widgets, preview
from .session_file import MAX_UPLOAD_MB, SESSION_FILE, assignment_versions, decode, encode

_DOWNLOAD = "_session_download"
_PREVIEW = "_session_preview"
_PENDING = "_session_confirmed"
_NOTICE = "_session_notice"
_UPLOAD = "_session_upload_generation"


def _session_bytes(data, filters, requested, genes, clusters, origins=None):
    """No widget access in this deferred download, shared with the ZIP."""
    content = None
    created = 0.0

    def build():
        nonlocal content, created
        if content is None or monotonic() - created >= ML_CACHE_TTL_SECONDS:
            selected = genes()
            scope = capture_cohort(data, filters, requested, selected["genes"])
            content = encode(scope, selected, clusters(), origins=origins)
            created = monotonic()
        return content

    return build


def session_download():
    return st.session_state.get(_DOWNLOAD)


def _stage():
    if _PREVIEW in st.session_state:
        st.session_state[_PENDING] = st.session_state[_PREVIEW][1]


def apply_pending(root):
    """Run after the confirmation callback but before navigation or cohort widgets."""
    pending = st.session_state.pop(_PENDING, None)
    if pending is None:
        return
    from . import cluster_session, session_genes
    from .gene_subset import clear_gene_subset

    document = pending.document
    saved = document["cohort"]
    try:
        check_selection_size(pending.samples, len(document["selection"]["genes"]))
        if pending.revision is None or cohort_revision(root, saved["dataset"]) != pending.revision:
            latest = preview(document, root)
            if latest != pending:
                st.session_state.pop(_PREVIEW, None)
                st.warning("The cohort changed after preview. Check the updated session summary before restoring.")
                return
        session_genes.validate(document["selection"])
        if document["clustering"] is not None:
            cluster_session.validate(document["clustering"])
        widgets = cohort_widgets(saved)
    except (ValueError, KeyError, TypeError, OSError, RuntimeError) as error:
        st.warning(f"Could not restore this session. {error}")
        return

    # Start a clean analysis. In particular no stale model, scan, plot or CSV
    # from the previous workspace should be reachable in the restored session.
    generation = st.session_state.get(_UPLOAD, 0) + 1
    for slot in ("active", "finder-candidates"):
        clear_gene_subset(slot)
    for key in list(st.session_state):
        if key != "_landing_animation_shown":
            del st.session_state[key]
    st.session_state.update(widgets)
    st.session_state[_UPLOAD] = generation
    st.session_state[TABS_KEY] = "Clustering"
    st.session_state["gene_source"] = "My list"
    session_genes.restore(document["selection"])
    if document["clustering"] is not None:
        cluster_session.restore(document["clustering"], reuse=pending.matches)
        if pending.matches:
            st.session_state["_loaded_versions"] = document["software"]
    st.session_state[_NOTICE] = ("Restored the saved selection." if pending.matches else
                                 "Restored the selection using current data. Saved cluster labels were discarded.")


def _describe(panel, checked):
    document = checked.document
    cohort, genes = document["cohort"], document["selection"]
    targets = ", ".join(cohort["tumor_types"]) or cohort["dataset"]
    panel.markdown(f"**{targets} · {cohort['endpoint']}**")
    panel.caption(f"{cohort['sample_count']:,} samples · {len(genes['genes']):,} genes · "
                  f"{len(cohort['subtypes'])} subtype filters · {document['created_utc'][:10]}")
    if cohort["subtypes"]:
        details = []
        for field, selected in cohort["subtypes"].items():
            values = ", ".join("(Missing)" if v is None else str(v) for v in selected[:4])
            if len(selected) > 4:
                values += f" +{len(selected) - 4}"
            details.append(f"{field} · {values}")
        panel.text(f" {cohort['combine_fields']} ".join(details))
    if cohort["exclude"]:
        panel.caption("LC Exclusion" if cohort["dataset"] == "Alcala-Carcinoid" else "NTL Exclusion")
    clusters = document["clustering"]
    if clusters is not None:
        from .clustering_record import _software

        changed = sorted({name for axis in ("samples", "genes") if clusters[axis]["assignments"]
                          and not (clusters[axis]["settings"] or {}).get("annotation")
                          for name, version in assignment_versions(document["software"], axis).items()
                          if version != _software()[name]})
        if changed:
            panel.info("Different software versions (" + ", ".join(changed)
                       + "). Recalculating clusters may change the saved assignments.")
        for axis in ("samples", "genes"):
            part = clusters[axis]
            methods = part["settings"] or {}
            if field := methods.get("annotation"):
                panel.text(f"Samples · {methods['reduction']} · Annotation · {field}")
                panel.caption("Groups are read from the current cohort when you restore.")
                continue
            algorithm = "Uploaded labels" if axis == "genes" and clusters["uploaded"] and clusters["cluster_genes"] else (
                methods.get("cluster_method") or "")
            method = " + ".join(filter(None, (methods.get("reduction"), algorithm)))
            count = len(set(label for _, label in part["assignments"]))
            panel.caption(f"{axis.title()} · {method or 'Off'} · {count} clusters")
    if checked.matches:
        panel.caption("Data match. Restoring replaces the current analysis and opens Clustering.")
    else:
        panel.warning(f"The data changed. {checked.measured:,} genes and {checked.samples:,} samples are available. "
                      "Recalculating replaces the current analysis without reusing saved cluster assignments.")
    panel.button("Restore session" if checked.matches else "Recalculate with current data",
                 on_click=_stage, key="restore_session", type="primary", width="stretch")


def _load(panel, root):
    generation = st.session_state.get(_UPLOAD, 0)
    incoming = panel.file_uploader("Load session", type=["json", "zip"], max_upload_size=MAX_UPLOAD_MB,
                                   key=f"load_session_{generation}",
                                   help=f"Choose a JSON up to 16 MB or a ZIP up to {MAX_UPLOAD_MB} MB containing {SESSION_FILE}.")
    if incoming is None:
        st.session_state.pop(_PREVIEW, None)
        return
    try:
        cached = st.session_state.get(_PREVIEW)
        if (cached is None or incoming.file_id != cached[0]
                or monotonic() - cached[2] >= ML_CACHE_TTL_SECONDS):
            st.session_state.pop(_PREVIEW, None)
            checked = preview(decode(incoming), root)
            st.session_state[_PREVIEW] = incoming.file_id, checked, monotonic()
        else:
            checked = cached[1]
            check_selection_size(checked.samples, len(checked.document["selection"]["genes"]))
    except (ValueError, KeyError, TypeError, OSError, RuntimeError) as error:
        panel.warning(f"Could not load this file. {error}")
        return
    _describe(panel, checked)


@st.fragment
def _session_controls(root, snapshot, issue):
    # Previewing a file or changing the filename should not refit the active analysis.
    if _PENDING in st.session_state:
        st.rerun()
    if snapshot is not None:
        name = st.text_input("Session name", value="SurvSig_session", key="session_name", max_chars=90)
        stem = re.sub(r'[^\w. -]+', '_', re.sub(r'\.json$', '', name.strip(), flags=re.I)).strip(". ")
        st.download_button("Save session", data=snapshot, file_name=(stem or "SurvSig_session") + ".json",
                           mime="application/json", icon=":material/download:", on_click="ignore",
                           key="save_session", width="stretch")
        st.caption("Saves the cohort, filters, genes, grouping settings and labels, including sample IDs.")
    elif issue:
        st.warning(issue)
    else:
        st.caption("Select genes to save your work or load a previous session below.")
    _load(st, root)


def render_session(root, data=None, selection=None, gene_source=None, filters=None, finder=None):
    """Always offer Load, including when the current selection cannot be clustered."""
    st.session_state.pop(_DOWNLOAD, None)
    if notice := st.session_state.pop(_NOTICE, None):
        st.sidebar.success(notice)
    snapshot = issue = None
    if data is None:
        from .cluster_session import clear

        clear()
    elif (getattr(selection, "mapping", None) is not None and selection.selected is not None
          and not selection.selected.empty):
        from . import cluster_session, session_genes

        finder_settings = finder.table if finder else None
        try:
            check_selection_size(len(data.expression.columns), len(selection.selected))
        except ValueError as error:
            issue = str(error)
        else:
            issue = session_genes.save_issue(selection, finder_settings)
        if not issue:
            # Keep just the already selected slice alive for a deferred download
            # when all filtered samples are represented, including partial rows.
            if selection.selected.columns.equals(data.expression.columns):
                data = replace(data, expression=selection.selected)
            payload = partial(session_genes.capture, selection, gene_source, finder_settings)
            snapshot = _session_bytes(data, filters or {}, st.session_state.get("tcga_tumor_type"),
                                      payload, cluster_session.prepare_capture(),
                                      st.session_state.get("_assignment_versions"))
            st.session_state[_DOWNLOAD] = snapshot
    with st.sidebar.expander("Session", icon=":material/save:"):
        _session_controls(root, snapshot, issue)
