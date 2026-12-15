"""Group the current expression samples without changing the cohort or gene axis."""

import pandas as pd
import streamlit as st

CLUSTER_MODE = "Clustering"
ANNOTATION_MODE = "Annotation"
GROUP_MODE_KEY = "sample_grouping_mode"
ANNOTATION_KEY = "sample_grouping_annotation"
MISSING_GROUP = "(Missing)"
_MODE_SETTINGS = "_sample_mode_settings"
_SHARED = ("clustering_seed", "z_score_toggle_clustering", "z_score_toggle_heatmap_heatmap")
_NMF_COLORS = ("top_color", "middle_color", "bot_color")
_MISSING = {
    "", "na", "nan", "n/a", "missing", "unknown", "not available", "[unknown]",
    "[not available]", "[not applicable]", "[not evaluated]", "[discrepancy]",
}
_RESERVED = {"Cluster", "Samples", "Time", "Status", "bcr_patient_barcode"}


def current_annotation() -> str | None:
    if st.session_state.get(GROUP_MODE_KEY) == ANNOTATION_MODE:
        return st.session_state.get(ANNOTATION_KEY)
    return None


def _labels(values: pd.Series) -> pd.Series:
    # Keep meaningful codes, including leading zeroes. The prepared lung cohorts
    # use NA_<field> placeholders where the original annotation was missing.
    text = values.astype("string").str.strip()
    lower = text.str.lower()
    missing = text.isna() | lower.isin(_MISSING) | lower.str.startswith("na_")
    return text.mask(missing, MISSING_GROUP).rename("Cluster")


def _has_groups(labels: pd.Series) -> bool:
    return labels[labels != MISSING_GROUP].nunique() >= 2


def annotation_groups(annotations: pd.DataFrame, field: str) -> pd.Series:
    """Only registered categorical tracks may supply a grouping, never endpoint columns."""
    if not isinstance(field, str) or field not in annotations or field in _RESERVED:
        raise ValueError("This sample annotation is unavailable.")
    labels = _labels(annotations[field])
    if not _has_groups(labels):
        raise ValueError("Select an annotation with at least two observed groups.")
    return labels


def _change_mode():
    """Restore applied settings before Streamlit mounts even the seed controls."""
    from .clustering_controls import CONSENSUS_NMF

    state = st.session_state
    target = state[GROUP_MODE_KEY]
    remembered = state.get(_MODE_SETTINGS, {}).get(target)
    if remembered:
        for key, value in remembered.items():
            if key not in state or state[key] != value:
                state[key] = value
    elif target == ANNOTATION_MODE and state.get("opt_dm") == CONSENSUS_NMF:
        # Consensus NMF produces its own classes and has no independent coordinates.
        state["opt_dm"] = "UMAP"


def remember_settings(settings, shape):
    """Reuse the session reader's control definitions, including method-specific keys."""
    from .cluster_session import sample_controls
    from .clustering_controls import CONSENSUS_NMF

    state = st.session_state
    controls = sample_controls(settings, shape)
    keys = list(controls) + list(_SHARED)
    if settings.reduction == CONSENSUS_NMF:
        keys.extend(_NMF_COLORS)
    mode = ANNOTATION_MODE if settings.annotation else CLUSTER_MODE
    state.setdefault(_MODE_SETTINGS, {})[mode] = {key: state[key] for key in keys if key in state}


def grouping_controls(panel, annotations):
    """Select a sample grouping and keep the selected track across reruns and filters."""
    state = st.session_state
    mode = panel.segmented_control(
        "Group samples by", (CLUSTER_MODE, ANNOTATION_MODE), required=True,
        default=None if GROUP_MODE_KEY in state else CLUSTER_MODE, key=GROUP_MODE_KEY,
        width="stretch", wrap=False, persist_state="page", on_change=_change_mode,
    )
    if mode == CLUSTER_MODE:
        return mode, None, None

    # Normalize only distinct levels when listing fields, even in PanCancer.
    # Only the selected track needs a label for every sample.
    fields = [
        field for field in annotations if isinstance(field, str) and field not in _RESERVED
        and _has_groups(_labels(pd.Series(annotations[field].unique())))
    ]
    if not fields:
        panel.info("No annotation has two observed groups. Adjust Subtype selection or choose Clustering.")
        return mode, None, None
    previous = state.get(ANNOTATION_KEY)
    if previous is not None and previous not in fields:
        # Never silently change to another scientific grouping after a filter.
        state[ANNOTATION_KEY] = None
    field = panel.selectbox(
        "Sample annotation", fields, key=ANNOTATION_KEY, persist_state="page",
        index=None if ANNOTATION_KEY in state else 0, placeholder="Choose an annotation",
        help="Groups follow the selected field. Reduction changes the view only.",
    )
    if not field:
        panel.info("Choose an annotation with at least two observed groups or change the filter.")
        return mode, None, None
    labels = annotation_groups(annotations, field)
    counts = labels.value_counts()
    with panel.popover(f"Group sizes · {len(counts)}", icon=":material/groups:", width="stretch"):
        st.dataframe(counts.rename_axis(field).reset_index(name="Samples"), hide_index=True, width="stretch")
    if MISSING_GROUP in counts:
        panel.caption(f"{counts[MISSING_GROUP]:,} without {field} · shown as {MISSING_GROUP}, excluded from group tests.")
    return mode, field, labels
