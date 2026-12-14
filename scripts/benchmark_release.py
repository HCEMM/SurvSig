"""Measure server-side UI paths on fixed inputs. Run each cohort in a fresh process."""
import argparse
from contextlib import redirect_stdout
import hashlib
import json
import os
from pathlib import Path
import resource
import statistics
import sys
import tempfile
from time import perf_counter
from unittest.mock import patch


def run():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("scope", choices=["george", "lung", "pan"])
    parser.add_argument("--project", type=Path, default=Path(__file__).resolve().parents[1])
    parser.add_argument("--repeat", type=int, default=5)
    parser.add_argument("--genes", type=int, default=500, help="Number of variable genes for the pan benchmark")
    args = parser.parse_args()
    project = args.project.resolve()
    os.chdir(project)
    sys.path.insert(0, str(project))
    from streamlit.testing.v1 import AppTest
    from survsig_remastered import analysis_tabs

    report = {"scope": args.scope, "measurements_ms": {}, "hashes": {}}
    at = AppTest.from_file(str(project / "app.py"), default_timeout=300)
    state = at.session_state
    state["_landing_animation_shown"] = True
    if args.scope != "george":
        state["active_collection"] = "TCGA"
        state["tcga_tumor_type"] = "PanCancer"
        if args.scope == "lung":
            state["tcga_loaded_types:PanCancer"] = ["LUAD", "LUSC"]
    if args.scope == "pan":
        from survsig_remastered.large_data import check_gene_count, check_saved_count, sample_limit
        report["sample_limit"] = sample_limit()
        import numpy as np
        from survsig_remastered.cohort_cache import disk_cached_tcga_tumor_types, load_disk_cached_cohort
        from survsig_remastered.gene_mapping import _read_gene_dictionary
        bundled = project / "assets"
        default = bundled if bundled.is_dir() else Path.home() / "SurvSig"
        root = Path(os.environ.get("SURVSIG_LEGACY_ROOT", default)).expanduser().resolve()
        dictionary = (root / "source_data/approved_symbols_sep.txt").resolve()
        info = dictionary.stat()
        approved, _, _ = _read_gene_dictionary(dictionary, (info.st_mtime_ns, info.st_ctime_ns, info.st_size))
        tumors = disk_cached_tcga_tumor_types(root)
        state["tcga_loaded_types:PanCancer"] = list(tumors)
        expression = load_disk_cached_cohort(root, "TCGA", tumor_types=tumors).expression
        check_saved_count(expression.shape[1])
        check_gene_count(expression.shape[1], args.genes)
        # Select in blocks to avoid a whole extra PanCancer copy.
        ranked = []
        for i in range(0, len(expression), 256):
            block = expression.iloc[i:i + 256]
            var = np.var(block.to_numpy(), axis=1, dtype=np.float64)
            ranked.extend((gene, value) for gene, value in zip(block.index, var)
                          if gene in approved and np.isfinite(value) and value > 0)
        if not 1 <= args.genes <= len(ranked):
            parser.error("Choose a positive gene count within the available variable genes.")
        genes = [g for g, _ in sorted(ranked, key=lambda pair: -pair[1])[:args.genes]]
        state["gl_maker_feature"] = "\n".join(genes)
        state["gene_input_mode"] = "Type or paste"
        report["genes_sha256"] = hashlib.sha256("\n".join(genes).encode()).hexdigest()
        del expression, block
    else:
        state["gene_source"] = "Demo"

    tables = {}
    original = analysis_tabs.render_result_download

    def capture(user, result, **kwargs):
        tables.clear()
        tables.update({key: result[path] for key, path in kwargs["paths"].items() if path in result})
        return original(user, result, **kwargs)

    def visit(name, repeat=1):
        times = []
        for _ in range(repeat):
            start = perf_counter()
            with redirect_stdout(sys.stderr):
                at.run()
            times.append(round((perf_counter() - start) * 1000, 2))
            if at.exception or at.error:
                raise RuntimeError([v.value for v in [*at.exception, *at.error]])
        report["measurements_ms"][name] = times
        print(name, statistics.median(times), file=sys.stderr, flush=True)
        keys = ("sample_clusters", "gene_clusters", "survival_summary", "survival_pairwise")
        if name == "first":
            report["first_tables"] = sorted(key for key in keys if key in tables)
            assert "survival_summary" in tables
            assert state["_clustering_heatmap_render"][1] and state["_clustering_survival_render"][1]
            assert not any(b.key == "hm_drawer" for b in at.button)
        start = perf_counter()
        frames = {key: tables[key].table for key in keys if key in tables}
        report.setdefault("table_access_ms", {})[name] = round((perf_counter() - start) * 1000, 2)
        for key, frame in frames.items():
            digest = hashlib.sha256(frame.to_csv().encode()).hexdigest()
            assert report["hashes"].setdefault(key, digest) == digest, key
        assert "sample_clusters" in tables
        report["samples"] = len(tables["sample_clusters"].table)
        report["genes"] = len(tables["expression"].table)

    with tempfile.TemporaryDirectory() as work, patch.dict(os.environ, SURVSIG_WORK_DIR=work), \
            patch.object(analysis_tabs, "render_result_download", capture):
        visit("first")
        visit("repeat", args.repeat)
        state["main_analysis_tabs"] = "Help"
        visit("switch")
        visit("help", args.repeat)
        state["main_analysis_tabs"] = "Clustering"
        visit("back")
        report["peak_mib"] = round(resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024, 1)
    print(json.dumps(report, indent=2))


if __name__ == "__main__":
    run()
