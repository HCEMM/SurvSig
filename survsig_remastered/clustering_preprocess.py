"""Prepare independent clustering and heatmap inputs from the selected genes."""

from dataclasses import dataclass, field, replace
from time import monotonic

import numpy as np
import pandas as pd
import streamlit as st
from scipy.stats import zscore

from .cache_policy import ML_CACHE_TTL_SECONDS
from .gene_subset import expression_values
from .numerical_cache import immutable_frame, register_prepared_inputs


def nonnegative_matrix(clustering: pd.DataFrame) -> pd.DataFrame:
    """Apply the original global minimum shift only for NMF or a Full export."""
    minimum = 0 if clustering.empty else clustering.min().min()
    return clustering - minimum if minimum < 0 else clustering


@dataclass
class _ShiftedInput:
    # A heatmap-only change shares this slot if the clustering input is unchanged.
    frame: pd.DataFrame | None = None


@dataclass(frozen=True)
class PreparedClustering:
    revision: tuple
    heatmap: pd.DataFrame
    clustering: pd.DataFrame
    created: float
    exclusions: dict[str, str] = field(default_factory=dict)
    _shifted: _ShiftedInput = field(default_factory=_ShiftedInput, compare=False)

    def register(self) -> None:
        shifted = self._shifted.frame
        if shifted is None or shifted is self.clustering:
            register_prepared_inputs(self.clustering)
        else:
            register_prepared_inputs(self.clustering, shifted)

    @property
    def nmf(self) -> pd.DataFrame:
        if self._shifted.frame is None:
            values = nonnegative_matrix(self.clustering)
            self._shifted.frame = (
                values if values is self.clustering else immutable_frame(values, copy_values=False)
            )
            self.register()
        return self._shifted.frame

    def nmf_export(self) -> pd.DataFrame:
        # A download callback may run outside the ScriptRunner. Do not retain
        # a second input matrix in the session solely because of an export.
        shifted = self._shifted.frame
        return nonnegative_matrix(self.clustering) if shifted is None else shifted


def clustering_inputs(
    selected: pd.DataFrame, z_clustering: bool, z_heatmap: bool,
) -> tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame]:
    return _prepare_inputs(selected, z_clustering, z_heatmap)[:3]


def _prepare_inputs(
    selected: pd.DataFrame, z_clustering: bool, z_heatmap: bool,
) -> tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame, dict[str, str]]:
    heatmap, clustering, excluded = _prepare_base(selected, z_clustering, z_heatmap)
    return heatmap, clustering, nonnegative_matrix(clustering), excluded


def _prepare_base(
    selected: pd.DataFrame, z_clustering: bool, z_heatmap: bool,
) -> tuple[pd.DataFrame, pd.DataFrame, dict[str, str]]:
    complete = np.isfinite(expression_values(selected)).all(axis=1)
    if not len(selected.columns):
        complete[:] = False
    excluded = dict.fromkeys(selected.index[~complete], "Incomplete expression")
    raw = selected.loc[complete]
    standardized = None
    if (z_clustering or z_heatmap) and not raw.empty:
        variable = raw.max(axis=1).ne(raw.min(axis=1))
        if not variable.all():
            excluded.update(dict.fromkeys(raw.index[~variable], "Zero variance"))
            raw = raw.loc[variable]
        if not raw.empty:
            values = zscore(expression_values(raw), axis=1)
            standardized = pd.DataFrame(values, index=raw.index, columns=raw.columns)

    heatmap = standardized if z_heatmap and standardized is not None else raw
    clustering = standardized if z_clustering and standardized is not None else raw
    return heatmap, clustering, excluded


def prepare_clustering(selected: pd.DataFrame, user_id: str) -> tuple[PreparedClustering, int]:
    controls = st.sidebar.expander("Seed & scaling")
    seed = controls.number_input(
        "Random state", min_value=1, max_value=2**32 - 1, value=42, key="clustering_seed",
        help="Reuse the same random state to reproduce a result. Consensus NMF uses its own initialization.",
    )
    z_clustering = controls.toggle(
        "Z-score for clustering", value=True, key="z_score_toggle_clustering",
    )
    z_heatmap = controls.toggle(
        "Z-score for heatmap", value=True, key="z_score_toggle_heatmap_heatmap",
    )
    # A session ID identifies one immutable cohort and sample scope.
    revision = (user_id, tuple(selected.index), tuple(selected.columns), z_clustering, z_heatmap)
    cached = st.session_state.get("_prepared_clustering")
    expired = not isinstance(cached, PreparedClustering) or monotonic() - cached.created >= ML_CACHE_TTL_SECONDS
    if expired or cached.revision != revision:
        heatmap_only = not expired and cached.revision[:-1] == revision[:-1] and selected.index.is_unique
        if heatmap_only and z_clustering:
            # Standardized clustering fixes the eligible gene rows for both heatmap settings.
            heatmap = (
                cached.clustering if z_heatmap else
                immutable_frame(selected.reindex(cached.clustering.index), copy_values=False)
            )
            cached = replace(cached, revision=revision, heatmap=heatmap)
        elif heatmap_only and not z_heatmap and "Zero variance" not in cached.exclusions.values():
            cached = replace(cached, revision=revision, heatmap=cached.clustering)
        else:
            heatmap, clustering, exclusions = _prepare_base(selected, z_clustering, z_heatmap)
            if heatmap_only and cached.clustering.index.equals(clustering.index):
                # Raw clustering also survives heatmap scaling unless the
                # zero-variance filter changed its eligible rows.
                cached = replace(cached, revision=revision, heatmap=immutable_frame(heatmap, copy_values=False))
            else:
                frozen = immutable_frame(clustering, copy_values=False)
                cached = PreparedClustering(
                    revision, frozen if heatmap is clustering else immutable_frame(heatmap, copy_values=False),
                    frozen, monotonic(), exclusions,
                )
        st.session_state["_prepared_clustering"] = cached

    if cached.exclusions:
        st.sidebar.caption(
            f"{len(cached.exclusions):,} genes were excluded because of missing expression values "
            "or zero variance during Z-scoring."
        )
    cached.register()
    return cached, seed
