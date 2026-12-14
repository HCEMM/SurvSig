"""Private session outputs. Preparing a download name does not create files."""
import os
import re
from pathlib import Path
from time import time
from uuid import uuid4

import streamlit as st

from .cache_policy import ML_CACHE_TTL_SECONDS

# Preserve the original public Full archive names, including the UUID.
_NAMES = {
    "expression": "selected_genes_{user_id}.csv",
    "nmf_expression": "selected_genes_nmf_{user_id}.csv",
    "annotations": "anno_{user_id}.csv",
    "sample_embedding": "selected_genes_dm_{user_id}.csv",
    "sample_clusters": "cluster_{user_id}.csv",
    "cluster_survival": "surv_{user_id}.csv",
    "gene_clusters": "cluster_gene_{user_id}.csv",
    "heatmap_png": "heatmap_{user_id}.png",
    "survival_png": "surv_plot_{user_id}.png",
    "heatmap_pdf": "heatmap_{user_id}.pdf",
    "survival_pdf": "surv_plot_{user_id}.pdf",
    "cox_input": "multi_db_{user_id}.csv",
    "contingency": "cont_mtx_{user_id}.csv",
    "component_counts": "comp_df_{user_id}.csv",
    "sample_scatter_2d": "scatter_2d_{user_id}.pdf",
    "sample_scatter_3d": "scatter_3d_{user_id}.pdf",
    "nmf_consensus": "nmf_cons_{user_id}.pdf",
    "chi_heatmap": "chi2_hm_{user_id}.pdf",
    "chi_counts": "chi2_bp_{user_id}.pdf",
    "gene_scatter_2d": "scatter_2d_gene_{user_id}.pdf",
    "gene_scatter_3d": "scatter_3d_gene_{user_id}.png",
    "cox_summary": "multi_var_info_{user_id}.tsv",
    "forest_pdf": "forest_{user_id}.pdf",
    "forest_png": "forest_{user_id}.png",
    "ssgsea_scores": "ssgsea_result_{user_id}.csv",
    "sample_correlation_colors": "color_corr_{user_id}.csv",
    "gene_embedding": "selected_genes_dm_gene_{user_id}.csv",
    "uploaded_gene_clusters": "user_gene_cluster_{user_id}.csv",
    "ssgsea_comparison_plot": "violin_box_compare_{user_id}.pdf",
    "gene_correlation_colors": "color_corr_gene_{user_id}.csv",
    "final_gene_list": "final_gene_list_{user_id}.csv",
    "not_dataset_genes": "not_dataset_genes_{user_id}.csv",
    "corrected_genes": "corrected_genes_{user_id}.csv",
    "cluster_colors": "cluster_colors_{user_id}.csv",
    "annotation_colors": "ht_annotation_colors_{user_id}.csv",
    "not_dictionary_genes": "not_dict_genes_{user_id}.csv",
    "survival_summary": "survival_info_{user_id}.csv",
    "survival_pairwise": "survival_info_pw_{user_id}.csv",
}

_FOLDER = re.compile(r"result_data_[0-9a-f]{8}-(?:[0-9a-f]{4}-){3}[0-9a-f]{12}")
_MARKER = ".survsig-active"
_LEASE = "_output_lease"


def session_paths():
    if "session_id" not in st.session_state:
        st.session_state["session_id"] = uuid4()
    user_id = str(st.session_state["session_id"])
    root = Path("result_data") / f"result_data_{user_id}"
    lease = st.session_state.get(_LEASE)
    if lease is not None and Path(lease.name).parent != root.absolute():
        st.session_state.pop(_LEASE, None)
    paths = {name: str(root / filename.format(user_id=user_id)) for name, filename in _NAMES.items()}
    return user_id, paths


def ensure_directory(directory: Path):
    """Called only for actual image/mmap writes. An open lock protects idle connected sessions."""
    directory = directory.absolute()
    if directory.is_symlink():
        raise ValueError("The session directory cannot be a symbolic link.")
    directory.mkdir(exist_ok=True, parents=True, mode=0o700)
    if not _FOLDER.fullmatch(directory.name) or directory.parent.name != "result_data":
        return
    import fcntl

    handle = st.session_state.get(_LEASE)
    if handle is None or Path(handle.name).parent != directory:
        handle = open(
            directory / _MARKER, "ab", opener=_open_marker)
        fcntl.flock(handle, fcntl.LOCK_SH)
        os.utime(handle.fileno())
        st.session_state[_LEASE] = handle


def _open_marker(name, flags):
    return os.open(name, flags | os.O_NOFOLLOW, 0o600)


def retired_outputs(root: Path, *, apply=False):
    """Report expired, explicitly managed folders only. Never traverse links or unowned data."""
    import fcntl

    if root.name != "result_data" or root.is_symlink() or not root.is_dir():
        raise ValueError("Expected the local result_data directory.")
    cutoff = time() - ML_CACHE_TTL_SECONDS
    counts = dict(unmanaged=0, protected=0, eligible=0, bytes=0, removed=0)
    for folder in root.iterdir():
        marker = folder / _MARKER
        if not _FOLDER.fullmatch(folder.name) or folder.is_symlink() or not marker.is_file() or marker.is_symlink():
            counts["unmanaged"] += 1
            continue
        try:
            with open(marker, "rb", opener=_open_marker) as lock:
                fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
                items = list(folder.iterdir())
                uid = folder.name.removeprefix("result_data_")
                known = {value.format(user_id=uid) for value in _NAMES.values()}
                known.update((_MARKER, ".gene-subset-active.npy", ".gene-subset-finder-candidates.npy"))
                known.update(f"corr_hm_{axis}{uid}.{fmt}" for axis in ("genes", "samples") for fmt in ("png", "pdf"))
                if any(p.name not in known or p.is_symlink() or not p.is_file()
                       or p.stat().st_mtime > cutoff for p in items):
                    counts["protected"] += 1
                    continue
                counts["eligible"] += 1
                counts["bytes"] += sum(p.stat().st_size for p in items)
                if apply:
                    for p in items:
                        if p != marker:
                            p.unlink()
                    marker.unlink()
                    folder.rmdir()
                    counts["removed"] += 1
        except OSError:
            counts["protected"] += 1
    return counts


if __name__ == "__main__":
    import argparse
    parser = argparse.ArgumentParser(description="Review expired SurvSig session artifacts (dry run by default).")
    parser.add_argument("--apply", action="store_true", help="Delete only unlocked, managed, expired files")
    print(retired_outputs(Path("result_data"), apply=parser.parse_args().apply))
