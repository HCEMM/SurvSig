import os
from pathlib import Path
from uuid import uuid4

import streamlit as st

from survsig_remastered.landing import landing_animation, wait_for_landing
from survsig_remastered.help_view import HELP_LABEL, TABS_KEY
from survsig_remastered.runtime import prepare_runtime

PROJECT_ROOT = Path(__file__).resolve().parent
TABS = (
    "Clustering", "Statistics", "ssGSEA", "Single Gene",
    "Ontology", "Genes Handling", "Gene Set Finder", HELP_LABEL,
)


_COMPACT_KEY = "compact_navigation"


def _choose_analysis() -> None:
    st.session_state[TABS_KEY] = st.session_state[_COMPACT_KEY]


def _navigation():
    # Keep one selected analysis when resizing, following guide links or using tabs.
    active = st.session_state.get(TABS_KEY, TABS[0])
    if active not in TABS:
        active = TABS[0]
        st.session_state[TABS_KEY] = active
    if st.session_state.get(_COMPACT_KEY) != active:
        st.session_state[_COMPACT_KEY] = active
    st.selectbox(
        "Analysis view", TABS, key=_COMPACT_KEY, label_visibility="collapsed",
        on_change=_choose_analysis,
    )
    return dict(zip(TABS, st.tabs(TABS, key=TABS_KEY, on_change="rerun")))


def _workload_reporter(tabs):
    """Use one banner while the filtered cohort loads and after mapping the list."""
    from survsig_remastered.large_data import workload_notice

    active = next((tab for name, tab in tabs.items() if tab.open and name != HELP_LABEL), None)
    if active is None:
        return None
    slot = active.empty()
    previous = None

    def report(samples=0, genes=0):
        nonlocal previous
        message = workload_notice(samples, genes)
        if message == previous:
            return
        if message:
            slot.warning(message, icon=":material/schedule:")
        else:
            slot.empty()
        previous = message

    return report


def main() -> None:
    assets = PROJECT_ROOT / "assets"
    default = assets if assets.is_dir() else Path.home() / "SurvSig"
    legacy_root = Path(os.environ.get("SURVSIG_LEGACY_ROOT", default)).expanduser().resolve()
    work_dir = Path(os.environ.get("SURVSIG_WORK_DIR", PROJECT_ROOT)).expanduser().resolve()
    try:
        prepare_runtime(work_dir, legacy_root)
    except (OSError, ValueError) as exc:
        st.set_page_config(page_title="SurvSig")
        st.error(f"Cannot prepare the SurvSig workspace: {exc}")
        return

    # Asset paths are relative to the app workspace. No external Python source is imported.
    os.chdir(work_dir)
    os.environ.setdefault("NUMBA_CACHE_DIR", str(work_dir / ".numba_cache"))
    st.set_page_config(
        page_title="SurvSig",
        page_icon="style_items/favicon.svg",
        layout="wide",
        initial_sidebar_state="auto",
        menu_items={
            "Report a bug": "mailto:kolos.nemes@hcemm.eu",
            "About": "https://www.hcemm.eu/teams/genomic-instability-and-cancer/cancer-genomics-and-epigenetics-core-group/",
        },
    )

    wait_for_landing(landing_animation)

    from survsig_remastered.ui import render_footer, render_shell

    from survsig_remastered.analysis_tabs import render_analysis_tabs
    from survsig_remastered.help_view import render_help
    from survsig_remastered.session_ui import apply_pending, render_session
    from survsig_remastered.selection import (
        render_cohort_selector,
        render_gene_source,
        render_global_subtypes,
    )

    apply_pending(legacy_root)
    render_shell()
    tabs = _navigation()
    if tabs["Help"].open:
        with tabs["Help"]:
            render_help()

    report_workload = _workload_reporter(tabs)

    try:
        data, scope = render_cohort_selector(legacy_root)
    except (OSError, ValueError) as exc:
        st.error(f"Cannot load the cohort: {exc}")
        data = None

    filters = {}
    try:
        filtered = render_global_subtypes(
            data, scope, filters=filters, root=legacy_root, report_workload=report_workload,
        ) if data is not None else None
    except (OSError, ValueError) as exc:
        st.error(f"Cannot load the selection. {exc}")
        filtered = None
    gene_source = render_gene_source()
    if filtered is None or not len(filtered.expression.columns):
        render_session(legacy_root)
        # An empty target pauses the handoff. The reference and applied
        # list are independent of this temporary sidebar selection.
        if gene_source != "finder":
            st.session_state.pop("_finder_applied", None)
        for key in ("_statistics_session", "_statistics_cox", "_export_samples", "_clustering_input",
                    "_genes_overview", "_prepared_clustering", "_active_survival_report", "result_scope"):
            st.session_state.pop(key, None)
        if filtered is not None:
            st.warning("No samples match the global subtype selection.")
        render_footer()
        return

    # Outcome changes invalidate KM, Cox and supervised selections through their
    # own keys. Keep fitted and restored clusters bound to the expression inputs.
    result_scope = scope, filtered.cache_token, tuple(filtered.expression.columns)
    if st.session_state.get("result_scope") != result_scope:
        st.session_state["result_scope"] = result_scope
        st.session_state["session_id"] = uuid4()

    render_analysis_tabs(tabs, filtered, legacy_root, gene_source, filters=filters, report_workload=report_workload)
    render_footer()


if __name__ == "__main__":
    main()
