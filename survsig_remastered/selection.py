from pathlib import Path

import streamlit as st

from .cohort import CohortData, subtype_samples
from .large_data import MAX_GENES, MAX_MATRIX_VALUES, gene_limit, over_limit, sample_limit
from .filtered_cohort import filtered_cohort
from .cohort_cache import (
    cohort_revision,
    disk_cached_tcga_tumor_types,
    load_disk_cached_cohort,
    project_cache_directory,
)
from .cohort_references import CDR, COLLECTION_HELP, GDC, STUDIES, cohort_help
from .ui import sidebar_section

PANCANCER = "PanCancer"
LUNG_COLLECTION = "Neuroendocrine Lung Neoplasms"
_SOURCE_KEY = "gene_source"
_SOURCES = {"My list": "manual", "Finder": "finder", "Demo": "demo"}
_GENE_LIMIT_HELP = (
    f"With {MAX_MATRIX_VALUES // MAX_GENES:,} samples or fewer, you can select up to **{MAX_GENES:,} genes**. "
    "Above that, the more samples you select, the fewer genes you can use.\n\n"
    f"The limit is **{MAX_MATRIX_VALUES / 1_000_000:g} million** measurements (samples × genes). "
    f"For example, 5,000 samples allow **{gene_limit(5_000):,} genes**. "
    "Samples without survival data count too."
)
ENDPOINT_LABELS = {
    "OS": "Overall",
    "DFI": "Disease-free Interval",
    "PFI": "Progression-free Interval",
    "DSS": "Disease Specific",
}


def tumor_type_defaults(requested: str, available: tuple[str, ...]) -> tuple[str, ...]:
    if requested == PANCANCER:
        return ()
    if requested not in available:
        raise ValueError(f"Unknown TCGA tumor type: {requested}")
    return (requested,)


def _select_all_tumors(key: str, available: tuple[str, ...]) -> None:
    st.session_state[key] = list(available)


def render_tumor_types(available: tuple[str, ...]) -> tuple[str, ...]:
    requested = st.sidebar.selectbox(
        "Cancer type",
        (PANCANCER, *available),
        key="tcga_tumor_type",
        help=cohort_help("TCGA"),
    )
    types_key = f"tcga_loaded_types:{requested}"
    selected = st.sidebar.multiselect(
        "Loaded tumor types",
        available,
        default=None if types_key in st.session_state else tumor_type_defaults(requested, available),
        key=types_key,
        disabled=requested != PANCANCER,
        placeholder="Choose one or more tumor types",
    )
    if requested == PANCANCER and len(selected) < len(available):
        st.sidebar.button("Select all tumor types", key="tcga_select_all", type="tertiary",
                          icon=":material/select_all:", on_click=_select_all_tumors, args=(types_key, available))
    return tuple(tumor for tumor in available if tumor in selected)


def available_tcga_types(root: Path) -> tuple[str, ...]:
    return _available_tcga_types(root, cohort_revision(root, "TCGA"))


@st.cache_data(show_spinner=False)
def _available_tcga_types(root: Path, revision: str) -> tuple[str, ...]:
    return disk_cached_tcga_tumor_types(root)


def cached_cohort(
    root: Path, cohort: str, endpoint: str, exclude: bool, tumor_types: tuple[str, ...], metadata_only=False,
) -> CohortData:
    if metadata_only and cohort == "TCGA":
        return _cached_tcga_metadata(
            root, endpoint, tumor_types, cohort_revision(root, cohort), project_cache_directory(),
        )
    return _cached_cohort(
        root, cohort, endpoint, exclude, tumor_types,
        cohort_revision(root, cohort), project_cache_directory(), metadata_only,
    )


@st.cache_resource(max_entries=2, show_spinner="Opening clinical annotations…")
def _cached_tcga_metadata(root, endpoint, tumor_types, revision, cache_dir):
    # Sidebar and Finder can each require one metadata and one expression view.
    # Small metadata previews must not evict their two assembled expression matrices.
    return load_disk_cached_cohort(
        root, "TCGA", endpoint=endpoint, exclude=False, tumor_types=tumor_types,
        cache_dir=cache_dir, metadata_only=True,
    )


@st.cache_resource(max_entries=2, show_spinner="Opening dataset…")
def _cached_cohort(
    root: Path, cohort: str, endpoint: str, exclude: bool, tumor_types: tuple[str, ...],
    revision: str, cache_dir: Path, metadata_only=False,
) -> CohortData:
    # Downstream tabs treat the cached frames as read-only.
    return load_disk_cached_cohort(
        root, cohort, endpoint=endpoint, exclude=exclude,
        tumor_types=tumor_types, cache_dir=cache_dir, metadata_only=metadata_only,
    )


def tcga_for_filters(root, tumors):
    """Filter the clinical rows before allocating a multi-tumor expression matrix."""
    if len(tumors) > 1:
        return cached_cohort(root, "TCGA", "OS", False, tumors, True)
    return cached_cohort(root, "TCGA", "OS", False, tumors)


def admitted_tcga(root, data, tumors, samples, *, preview=False, reference=False):
    """Retain the gene universe of the loaded types and assemble just the selected columns."""
    from .tcga import tcga_with_endpoint
    from .filtered_cohort import tcga_subset

    if data.expression.columns.equals(samples):
        if not preview:
            st.session_state.pop("_filtered_reference" if reference else "_filtered_active", None)
        full = cached_cohort(root, "TCGA", "OS", False, tumors)
        if data.cache_token != full.cache_token or not samples.equals(full.expression.columns):
            raise ValueError("The TCGA data changed. Refresh the selection.")
        return tcga_with_endpoint(full, data.endpoint)
    return tcga_subset(root, data, tumors, samples, preview=preview, reference=reference)


def render_cohort_selector(root: Path) -> tuple[CohortData | None, tuple]:
    from .lung import LUNG_COHORTS

    sidebar_section("Cohort", "database")
    collection = st.sidebar.selectbox(
        "Collection", (LUNG_COLLECTION, "TCGA"), key="active_collection", help=COLLECTION_HELP,
    )
    endpoint, exclude, tumor_types = "OS", False, ()
    if collection == "TCGA":
        from .tcga import tcga_available_endpoints, tcga_with_endpoint

        cohort = collection
        tumor_types = render_tumor_types(available_tcga_types(root))
        st.sidebar.caption(f"[TCGA ↗]({STUDIES['TCGA'].url}) · [PanCanAtlas ↗]({GDC}) · [TCGA-CDR ↗]({CDR.url})")
        if not tumor_types:
            if st.session_state.get("main_analysis_tabs") != "Help":
                st.info("Choose at least one tumor type in the sidebar or use **Select all tumor types** "
                        "to include the full TCGA PanCancer cohort.")
            return None, ()

        data = tcga_for_filters(root, tumor_types)
        endpoints = tcga_available_endpoints(data) or ("OS",)
        endpoint = st.sidebar.selectbox(
            "Survival endpoint", endpoints,
            format_func=ENDPOINT_LABELS.__getitem__,
            key="tcga_endpoint",
            help=f"{CDR.summary}\n\n{CDR.link}",
        )
        data = tcga_with_endpoint(data, endpoint)
    else:
        cohort = st.sidebar.selectbox(
            "Dataset", LUNG_COHORTS, key="active_dataset",
            help=cohort_help(st.session_state.get("active_dataset", LUNG_COHORTS[0])),
        )
        st.sidebar.caption(STUDIES[cohort].link)
        if cohort == "Alcala-Carcinoid":
            exclude = st.sidebar.checkbox("LC Exclusion", key="alcala_exclusion")
            if not exclude:
                st.sidebar.caption("LC1, LC2 and LC3 samples have expression data but no survival endpoint. "
                                   "Select LC Exclusion to leave them out of all analyses.")
        if cohort == "Rousseaux-Mixed(non-NE)":
            exclude = st.sidebar.checkbox("NTL Exclusion", key="rousseaux_exclusion")
            if not exclude:
                st.sidebar.caption("Non-tumoral lung (NTL) samples have no survival endpoint. "
                                   "Select NTL Exclusion to leave them out of all analyses.")
            endpoint = st.sidebar.selectbox(
                "Survival endpoint", ("OS", "DFI"),
                format_func=ENDPOINT_LABELS.__getitem__,
                key="rousseaux_endpoint",
            )
        data = cached_cohort(root, cohort, endpoint, exclude, tumor_types)

    return data, (cohort, tumor_types, exclude)


def render_global_subtypes(data: CohortData, scope: tuple, *, filters: dict | None = None, root=None,
                           report_workload=None) -> CohortData | None:
    panel = st.sidebar.expander("Subtype selection", expanded=False)
    if filters is not None:
        filters.clear()
        if data.cohort == "TCGA":
            filters["tumor_types"] = scope[1]
        elif data.cohort in ("Alcala-Carcinoid", "Rousseaux-Mixed(non-NE)"):
            filters["exclude_LC" if data.cohort == "Alcala-Carcinoid" else "exclude_NTL"] = scope[2]
    return render_subtype_filter(data, scope, panel, filters=filters, root=root, report_workload=report_workload)


def start_demo() -> None:
    """Welcome callback, executed before the source control is created."""
    st.session_state.pop("_restored_genes", None)
    st.session_state[_SOURCE_KEY] = "Demo"


def _on_gene_source_change() -> None:
    """Open Finder on selection, leaving later tab choices untouched."""
    from .help_view import TABS_KEY

    st.session_state.pop("_restored_genes", None)
    if st.session_state[_SOURCE_KEY] == "Finder":
        st.session_state[TABS_KEY] = "Gene Set Finder"


def render_gene_source() -> str:
    sidebar_section("Gene source", "genetics")
    if st.session_state.get(_SOURCE_KEY) not in _SOURCES:
        st.session_state.pop(_SOURCE_KEY, None)
    choice = st.sidebar.segmented_control(
        "Gene source", tuple(_SOURCES), default=None if _SOURCE_KEY in st.session_state else "My list",
        required=True, key=_SOURCE_KEY,
        width="stretch", wrap=False, label_visibility="collapsed", on_change=_on_gene_source_change,
    )
    if choice == "Demo":
        st.sidebar.caption("NE50 · 50 genes in 2 groups")
    elif choice == "Finder":
        st.sidebar.caption("Select genes in Gene Set Finder.")
    return _SOURCES[choice or "My list"]


def _subtype_labels(values):
    """Keep subtype_options order and raw keys, counting before the panel's filters."""
    # Use observed values in source order even for categoricals with unused levels.
    counts = values.astype(object).value_counts(sort=False).to_dict()
    labels = {value: f"{value} ({count:,})" for value, count in counts.items()}
    if missing := len(values) - sum(counts.values()):
        labels[None] = f"(Missing) ({missing:,})"
    return labels


def render_subtype_filter(data: CohortData, scope: tuple, panel, *, filters: dict | None = None, root=None,
                          report_workload=None, on_change=None) -> CohortData | None:
    persistence = "page" if scope and scope[0] == "finder_reference" else None
    mode = panel.radio(
        "Combine fields", ("OR", "AND"), horizontal=True,
        key=f"subtype_mode:{scope}", persist_state=persistence, on_change=on_change,
    )
    selected = {}
    grid = panel.grid(3, min_column_width=170) if persistence else None
    for field in data.subtype_fields:
        labels = _subtype_labels(data.annotations[field])
        choices = tuple(labels)
        key = f"subtype:{scope}:{field}"
        if persistence and key in st.session_state:
            # Local TCGA types and lung exclusions can change the available labels.
            previous = st.session_state[key]
            remaining = [v for v in previous if v in choices] if len(choices) > 1 else []
            if remaining != previous:
                st.session_state[key] = remaining
        if len(choices) > 1:
            target = grid.cell() if grid is not None else panel
            selected[field] = target.multiselect(
                field,
                choices,
                format_func=labels.__getitem__,
                key=key, persist_state=persistence, on_change=on_change,
            )

    samples = subtype_samples(data, selected, mode=mode)
    if filters is not None:
        filters["combine_fields"] = mode
        filters.update({f"filter: {key}": values for key, values in selected.items() if values})
    summary = panel if persistence else st.sidebar
    n = len(samples)
    limit = sample_limit()
    summary.caption(f"{n:,} of {data.expression.shape[1]:,} samples selected"
                    + (f" · limit {limit:,}" if limit and data.expression.shape[1] > limit else ""))
    if over_limit(n):
        st.session_state.pop("_filtered_reference" if persistence else "_filtered_active", None)
        control = ("**Finder subtype selection**" if persistence else
                   "**Loaded tumor types** or **Subtype selection**" if data.cohort == "TCGA"
                   else "**Subtype selection**")
        notice = (f"**{n:,} samples selected · limit {limit:,}**  \n"
                  f"Use {control} to remove at least {n - limit:,} samples. "
                  "Analysis is paused. No samples were dropped automatically.")
        summary.warning(notice)
        if st.session_state.get("main_analysis_tabs") != "Help":
            st.info(notice)
        return None
    if n and not persistence:
        if report_workload is not None:
            report_workload(n)
        unit = "sample" if n == 1 else "samples"
        summary.caption(f"Up to **{gene_limit(n):,} genes** for {n:,} {unit}", help=_GENE_LIMIT_HELP)
    if root is not None and data.cohort == "TCGA" and not data.expression.shape[0] and n:
        if persistence:
            return admitted_tcga(root, data, filters["tumor_types"], samples, reference=True)
        return admitted_tcga(root, data, scope[1], samples)
    return filtered_cohort(data, selected, mode, reference=bool(persistence), samples=samples)
