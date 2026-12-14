import sys
from types import SimpleNamespace

import pandas as pd
import pytest

from survsig_remastered.analysis_tabs import (
    _ssgsea_heatmap_inputs,
    _ssgsea_survival_variables,
    _zscore_frame,
    legacy_views,
)


def test_legacy_zscore_keeps_gene_and_sample_ids_for_dataframe_consumers():
    expression = pd.DataFrame(
        [[1.0, 3.0], [8.0, 6.0]], index=["RB1", "ASCL1"], columns=["001", "012"]
    )
    expected = pd.DataFrame(
        [[-1.0, 1.0], [1.0, -1.0]], index=expression.index, columns=expression.columns
    )
    pd.testing.assert_frame_equal(
        _zscore_frame(expression, axis=1, nan_policy="omit"), expected
    )


@pytest.mark.parametrize(
    ("sample_field", "clusters"),
    [("Samples", {}), ("bcr_patient_barcode", {"Cluster": ["01", "02"]})],
)
def test_ssgsea_input_keeps_all_annotations_and_restores_sample_field(
    tmp_path, sample_field, clusters
):
    annotations = tmp_path / "annotations.csv"
    colors = tmp_path / "colors.csv"
    pd.DataFrame(
        {"Treatment": ["nan", "Yes"], **clusters}, index=["001", "002"]
    ).to_csv(annotations)

    _ssgsea_heatmap_inputs(
        {"annotations": str(annotations), "annotation_colors": str(colors)}, sample_field
    )

    saved = pd.read_csv(annotations, dtype=str, keep_default_na=False)
    assert saved[sample_field].tolist() == ["001", "002"]
    assert saved["Treatment"].tolist() == ["nan", "Yes"]
    assert saved["Cluster"].tolist() == clusters.get("Cluster", ["Samples", "Samples"])
    assert pd.read_csv(colors).columns.tolist() == ["column", "type", "color"]


def test_ssgsea_missing_tcga_categories_use_the_legacy_reference_sentinel(monkeypatch):
    features = pd.DataFrame(
        {
            "Subtype": pd.Series(["A", pd.NA, "B"], dtype="string"),
            "Stage": ["I", None, "IV"],
            "Cluster": ["Low", "High", "High"],
            "Time": [2.0, 3.0, 4.0],
            "Status": ["1.0", "0.0", "0.0"],
        }
    )
    fields = ["Subtype", "Stage", "Cluster"]
    monkeypatch.setitem(
        sys.modules,
        "Scripts.multivariate_analysis",
        SimpleNamespace(sg_ssgsea_multi_data=lambda *_: (features, fields, fields)),
    )

    normalized, filtered, available = _ssgsea_survival_variables(
        "TCGA", None, None, None, None
    )

    assert normalized["Subtype"].tolist() == ["A", "nan", "B"]
    assert normalized["Stage"].tolist() == ["I", "nan", "IV"]
    pd.testing.assert_frame_equal(
        normalized[["Time", "Status"]], features[["Time", "Status"]]
    )
    assert filtered == available == fields


def test_legacy_views_keep_global_samples_and_only_complete_survival():
    data = SimpleNamespace(
        cohort="TCGA",
        expression=pd.DataFrame([[1.0, 2.0]], index=["TP53"], columns=["b", "a"]),
        annotations=pd.DataFrame(
            {"Cancer Type": ["LUAD", "BRCA", "LUAD"], "AJCC Stage": ["II", "III", "I"]},
            index=["a", "excluded", "b"],
        ),
        survival=pd.DataFrame({"Time": [17.0], "Status": [1]}, index=["a"]),
    )

    views = legacy_views(data)

    assert views.annotations.index.name == "bcr_patient_barcode"
    assert views.annotations.index.tolist() == ["b", "a"]
    assert views.clinical.index.tolist() == ["a"]
    assert views.clinical[["Time", "Status"]].iloc[0].tolist() == [17.0, 1]
    assert views.cancer_type == "LUAD"


def test_lung_adapters_have_sample_index_and_no_tcga_placeholders():
    data = SimpleNamespace(
        cohort="George-SCLC",
        expression=pd.DataFrame([[1]], index=["TP53"], columns=["s1"]),
        annotations=pd.DataFrame({"NAPY": ["A"]}, index=["s1"]),
        survival=pd.DataFrame({"Time": [20.0], "Status": [0]}, index=["s1"]),
    )

    views = legacy_views(data)

    assert views.annotations.index.name == "Samples"
    assert views.clinical.index.name == "sample"
    assert views.clinical.columns.tolist() == ["Time", "Status"]
    assert views.cancer_type is None


def test_finder_handoff_uses_active_cohort_values_in_cohort_order():
    from survsig_remastered.gene_subset import subset_expression

    expression = pd.DataFrame(
        [[15, 20, None], [10, 5, None], [4, 7, None], [None, None, None]],
        index=["ASCL1", "TP53", "NEUROD1", "RB1"],
        columns=["001", "022", "035"],
    )
    genes = pd.Index(["TP53", "MUC5AC", "RB1", "ASCL1", "TP53"])

    selected = subset_expression(expression, genes, complete=False)

    pd.testing.assert_frame_equal(selected, expression.loc[["ASCL1", "TP53"], ["001", "022"]])
    assert subset_expression(expression, pd.Index(["MUC5AC"]), complete=False).empty
