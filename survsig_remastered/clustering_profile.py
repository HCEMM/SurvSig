"""Preserve the settings CSV identifier and migrate open sessions to Remastered."""

import streamlit as st


PROFILE_KEY = "clustering_profile"
REMASTERED = "Remastered"
ORIGINAL = "Original SurvSig settings"


def discard_legacy_profile() -> None:
    """Keep live user edits while retiring the old preset's separate form values."""
    state = st.session_state
    if PROFILE_KEY in state:
        del state[PROFILE_KEY]
        for key in list(state):
            if isinstance(key, str) and key.startswith("original:"):
                del state[key]
    # The old preset used a different default for small coordinate axes, even
    # when their method was hidden by switching to the correlation view.
    for key in ("pot_clust", "pot_clust_genes"):
        previous = state.pop(f"_{key}_small_default", None)
        if previous != "Gaussian Mixture Model":
            continue
        choices = state.get(f"_{key}_choices", {})
        if choices.get(False) == previous:
            choices.pop(False)
        if not state.get(f"_{key}_family") and state.get(key) == previous:
            state.pop(key)
