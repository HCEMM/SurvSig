"""Finder-only cohort controls. Copying from the sidebar is a one-time action."""

from pathlib import Path

import streamlit as st

from .cohort import CohortData
from .selection import available_tcga_types, cached_cohort, render_subtype_filter, tcga_for_filters
from .tcga import tcga_with_endpoint


_EXCLUSIONS = {"Alcala-Carcinoid": "LC", "Rousseaux-Mixed(non-NE)": "NTL"}
REFERENCE_PENDING = "_finder_reference_pending"


def _mark_pending():
    # A tab switch can preempt this rerun before the editor sees the new samples.
    st.session_state[REFERENCE_PENDING] = True


def _tumors(panel, root, snapshot):
    available = available_tcga_types(root)
    key = "gf_tumor_types"
    if snapshot is not None:
        st.session_state[key] = list(snapshot.get("tumor_types", available))
    chosen = panel.multiselect(
        "Finder tumor types", available, key=key, persist_state="page", wrap=False, on_change=_mark_pending,
        default=None if key in st.session_state else available, select_all=True,
        placeholder="Choose one or more tumor types",
        help="Finder starts with all TCGA tumor types, independently of the sidebar.",
    )
    return tuple(name for name in available if name in chosen)


def select_reference(
    active: CohortData, legacy_root: Path, basis: str, filters: dict | None = None,
    *, reference_filters: dict | None = None,
) -> CohortData | None:
    """Select a ranking cohort from shared sources and private, persistent filters.

    The application passes the current sidebar filters. Standalone panels without
    a sidebar use their supplied cohort as the complete source for its dataset.
    """
    same = active.cohort == basis
    endpoint = active.endpoint if same else "OS"
    scope = ("finder_reference", basis)
    local = reference_filters if reference_filters is not None else {}
    local.clear()

    bar = st.container(horizontal=True, vertical_alignment="center")
    summary = bar.empty()
    can_copy = same and filters is not None
    copy = bar.button(
        "Copy sidebar selection", key="gf_copy_sidebar", icon=":material/content_copy:",
        disabled=not can_copy,
        help=("Copy the current sample filters once. Later sidebar changes leave Finder unchanged."
              if can_copy else "Choose the same reference cohort as the sidebar to copy its filters."),
    )
    reset = bar.button(
        "All samples", key="gf_all_samples", type="tertiary", icon=":material/filter_alt_off:",
        help="Clear all Finder sample filters. The sidebar stays unchanged.",
    )
    # Resolve button clicks against this run's sidebar values, before any local
    # widgets are created. Unselected fields replace any old Finder choices.
    snapshot = filters if copy and can_copy else {} if reset else None
    if snapshot is not None:
        _mark_pending()
    panel = st.expander("Finder subtype selection", icon=":material/tune:")
    panel.caption("These filters control the reference samples used to rank genes.")
    if same and filters is None:
        data = active
    elif basis == "TCGA":
        tumors = _tumors(panel, legacy_root, snapshot)
        local["tumor_types"] = tumors
        if not tumors:
            st.session_state.pop("_filtered_reference", None)
            summary.caption("**TCGA** · No Finder tumor types selected")
            st.info("Choose at least one tumor type in Finder subtype selection or select All samples.")
            return None
        data = tcga_with_endpoint(tcga_for_filters(legacy_root, tumors), endpoint)
    else:
        exclude = False
        if code := _EXCLUSIONS.get(basis):
            key = f"gf_exclude:{basis}"
            if snapshot is not None:
                st.session_state[key] = snapshot.get(f"exclude_{code}", False)
            exclude = panel.checkbox(f"{code} Exclusion", key=key, persist_state="page", on_change=_mark_pending)
            local[f"exclude_{code}"] = exclude
        data = cached_cohort(legacy_root, basis, endpoint, exclude, ())

    if snapshot is not None:
        st.session_state[f"subtype_mode:{scope}"] = snapshot.get("combine_fields", "OR")
        for field in data.subtype_fields:
            st.session_state[f"subtype:{scope}:{field}"] = list(snapshot.get(f"filter: {field}", ()))
    source = render_subtype_filter(data, scope, panel, filters=local, root=legacy_root, on_change=_mark_pending)
    if source is not None:
        summary.caption(
            f"**{basis}** · {source.expression.shape[1]:,} reference samples · "
            f"{active.expression.shape[1]:,} active samples"
        )
    return source
