"""Smoke-test an isolated release with real assets, no legacy Python imports and no user output."""
from io import BytesIO
import os
from pathlib import Path
import sys
import tempfile
from unittest.mock import patch
from zipfile import ZipFile

import pandas as pd
from streamlit.testing.v1 import AppTest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

from survsig_remastered import analysis_tabs, results_export, session_data, session_file
from survsig_remastered.ontology_reference import GO_ASPECTS, load_reference


def check():
    os.chdir(ROOT)
    assets = ROOT / "assets"
    if not assets.is_dir():
        raise ValueError("Run this copy from the directory built using prepare_release.py --assets.")
    at = AppTest.from_file(str(ROOT / "app.py"), default_timeout=240)
    state = at.session_state
    state["_landing_animation_shown"] = True
    active = {}
    original = analysis_tabs.render_result_download

    def capture(user, tables, **kwargs):
        active.clear()
        active.update(tables=tables, paths=kwargs["paths"])
        return original(user, tables, **kwargs)

    def visit(tab):
        state["main_analysis_tabs"] = tab
        at.run()
        assert not at.error and not at.exception, [e.value for e in [*at.error, *at.exception]]
        assert not any(name.split(".")[0] in ("Scripts", "rpy2") for name in sys.modules)
        print(tab, "ok", len(active["tables"]), flush=True)

    def export():
        ids = state["_export_samples"]
        content = results_export.build_result_zip(None, **active, samples=ids, standard=True,
                                                  session_file=state["_session_download"])
        file = BytesIO(content)
        file.name = "test.zip"
        doc = session_file.decode(file)
        with ZipFile(file) as z:
            assert set(z.namelist()) == set(pd.read_csv(z.open("files.csv")).File)
            samples = pd.read_csv(z.open("clustering/samples.csv"))
            assert tuple(samples.Sample) == ids
            return doc, {key: z.read("clustering/" + key + ".csv") for key in
                         ("samples", "survival_summary", "survival_pairwise")}

    with tempfile.TemporaryDirectory() as work, patch.dict(os.environ, SURVSIG_WORK_DIR=work), \
            patch.object(analysis_tabs, "render_result_download", capture):
        os.environ.pop("SURVSIG_LEGACY_ROOT", None)
        os.environ.pop("SURVSIG_ONTOLOGY_DIR", None)
        for aspect in (*GO_ASPECTS, "REACTOME", "MEDICUS"):
            load_reference(aspect)
        visit("Clustering")
        assert Path(work, "source_data").resolve() == (assets / "source_data").resolve()
        assert not list(Path(work, "result_data").iterdir())
        state["gene_source"] = "Demo"
        visit("Clustering")
        doc, before = export()
        for tab in ("Statistics", "ssGSEA", "Single Gene", "Ontology", "Genes Handling", "Gene Set Finder", "Help"):
            visit(tab)
            assert export()[1] == before
        state["_session_confirmed"] = session_data.preview(doc, assets)
        visit("Clustering")
        assert export()[0]["clustering"] == doc["clustering"]
        assert export()[1] == before
        state["active_collection"] = "TCGA"
        state["tcga_tumor_type"] = "PanCancer"
        state["tcga_loaded_types:PanCancer"] = ["LUAD", "LUSC"]
        visit("Clustering")
        assert len(state["_export_samples"]) == 1016
        tcga, before_repeat = export()
        assert state["_clustering_heatmap_render"][1] and state["_clustering_survival_render"][1]
        assert not any(b.key == "hm_drawer" for b in at.button)
        visit("Clustering")
        assert export()[1] == before_repeat
        state["_session_confirmed"] = session_data.preview(tcga, assets)
        visit("Clustering")
        unchanged_id = state["session_id"]
        saved = state["_prepared_clustering"]
        at.selectbox(key="tcga_endpoint").select("PFI")
        visit("Clustering")
        changed, after = export()
        assert changed["cohort"]["endpoint"] == "PFI"
        assert state["session_id"] == unchanged_id and state["_prepared_clustering"] is saved
        assert changed["clustering"] == tcga["clustering"]
        assert before_repeat["survival_summary"] != after["survival_summary"]
        assert any("Using saved" in caption.value for caption in at.caption)
        print("Verified 8 views, automatic PanCancer plots, stable exports, OS to PFI and restored assignments.")


if __name__ == "__main__":
    check()
