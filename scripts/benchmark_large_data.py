"""Measure server reruns with a generated five-set upload. Requires the local TCGA assets."""
import argparse
from contextlib import chdir, redirect_stdout
from hashlib import sha256
import json
import os
from pathlib import Path
import resource
import sys
from tempfile import TemporaryDirectory
from time import perf_counter
from unittest.mock import patch

import numpy as np
import pandas as pd
from streamlit.testing.v1 import AppTest

PROJECT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(PROJECT))
# The December release contains exactly 5,000 samples in this selection.
SUBTYPES = ("BRCA", "UCEC", "HNSC", "LGG", "LUAD", "THCA", "SKCM", "COAD", "BLCA")


def make_upload(root, expression, count):
    from survsig_remastered.gene_mapping import _read_gene_dictionary

    path = (root / "source_data/approved_symbols_sep.txt").resolve()
    info = path.stat()
    approved, _, _ = _read_gene_dictionary(path, (info.st_mtime_ns, info.st_ctime_ns, info.st_size))
    population = [name for name in expression.index if name in approved]
    candidates = np.random.default_rng(42).choice(population, 1350, replace=False)
    span = np.ptp(expression.loc[candidates].to_numpy(), axis=1)
    genes = candidates[np.isfinite(span) & (span > 0)][:count]
    assert len(genes) == count
    sizes = np.diff(np.linspace(0, count, 6, dtype=int))
    return pd.DataFrame({"Gene": genes, "Group": np.repeat(["G1", "G2", "G3", "G4", "G5"], sizes)}
                        ).to_csv(index=False).encode()


def benchmark(all_samples):
    from survsig_remastered.large_data import gene_limit, workload_notice
    from survsig_remastered.selection import available_tcga_types, cached_cohort

    default = PROJECT / "assets" if (PROJECT / "assets").is_dir() else Path.home() / "SurvSig"
    root = Path(os.environ.get("SURVSIG_LEGACY_ROOT", default)).expanduser().resolve()
    report = {"all_samples": all_samples, "steps": {}}
    app = AppTest.from_file(str(PROJECT / "app.py"), default_timeout=300)
    state = app.session_state
    state["_landing_animation_shown"] = True
    state["active_collection"] = "TCGA"
    state["gene_source"] = "My list"
    state["main_analysis_tabs"] = "Genes Handling"

    def visit(name):
        start = perf_counter()
        app.run()
        report["steps"][name] = {
            "seconds": round(perf_counter() - start, 4),
            "process_peak_mib": round(resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024, 1),
        }
        assert not app.exception and not app.error, [item.value for item in [*app.exception, *app.error]]
        return [item.value for item in app.caption]

    def interactive_layers():
        return [
            layer for chart in app.get("plotly_chart")
            for layer in json.loads(chart.proto.spec)["data"] if layer["type"] == "scattergl"
        ]

    visit("empty")
    assert app.selectbox(key="tcga_tumor_type").value == "PanCancer"
    assert app.multiselect(key="tcga_loaded_types:PanCancer").value == []
    app.button(key="tcga_select_all").click()
    visit("limit")
    assert any("Analysis is paused" in item.value for item in app.warning)
    if all_samples:
        os.environ.pop("SURVSIG_MAX_SAMPLES")
    else:
        cancer = next(field for field in app.multiselect if field.label == "Cancer Type")
        for subtype in SUBTYPES:
            cancer.select(subtype)
    visit("selection")
    if all_samples:
        matrix = cached_cohort(root, "TCGA", "OS", False, available_tcga_types(root)).expression
    else:
        matrix = state["_filtered_active"][2]
    n = matrix.shape[1]
    assert n == (10205 if all_samples else 5000)
    assert [w.value for w in app.warning] == [workload_notice(n)]
    count = min(1200, gene_limit(n))
    content = make_upload(root, matrix, count)
    del matrix
    report.update(samples=n, genes=count, groups=5, upload_sha256=sha256(content).hexdigest())
    app.file_uploader(key="gene_uploader").upload("example.csv", content, "text/csv")
    visit("upload")
    app.toggle(key="remastered_uploaded_clusters").set_value(True)
    assert any(f"{count:,} genes" in text and "5 gene groups" in text for text in visit("groups"))
    assert [w.value for w in app.warning] == [workload_notice(n, count)]
    for tab in ("ssGSEA", "Single Gene"):
        state["main_analysis_tabs"] = tab
        visit(tab)
        assert sum(w.value == workload_notice(n, count) for w in app.warning) == 1
        assert next(field for field in app.selectbox if field.label == "Step").value == 5
        if tab == "ssGSEA":
            assert sum(len(layer["text"]) for layer in interactive_layers()) == 6 * n
        visit(tab + " repeat")
        next(button for button in app.button if button.label == "Apply grouping").click()
        visit(tab + " survival")
        assert len(interactive_layers()) >= 2
        visit(tab + " survival repeat")
        next(field for field in app.segmented_control if field.label == "Result view").set_value("Compare")
        visit(tab + " compare")
        assert interactive_layers()
    return report


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--all-samples", action="store_true", help="Use the full PanCancer cohort and default limits")
    args = parser.parse_args()
    with TemporaryDirectory() as work, chdir(PROJECT), patch.dict(
        os.environ, SURVSIG_WORK_DIR=work, SURVSIG_MAX_SAMPLES="5000"
    ), redirect_stdout(sys.stderr):
        result = benchmark(args.all_samples)
    print(json.dumps(result, indent=2))
