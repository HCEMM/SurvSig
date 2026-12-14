import pandas as pd
import pytest


def test_expression_inputs_follow_cluster_files_and_keep_annotation_labels(tmp_path):
    from survsig_remastered.expression_heatmap import (
        prepare_expression_inputs,
        read_inputs,
    )

    matrix = tmp_path / "matrix.csv"
    row_clusters = tmp_path / "row.csv"
    column_clusters = tmp_path / "column.csv"
    annotations = tmp_path / "annotations.csv"
    colors = tmp_path / "colors.csv"
    matrix.write_text("gene,001,002,003\nB,1,2,3\nA,4,5,6\n")
    row_clusters.write_text("Names,Cluster\nA,First\nB,Second\n")
    column_clusters.write_text("Samples,Cluster\n003,S2\n001,S1\n")
    annotations.write_text("sample,Cluster,Stage,Unused\n001,S1,2,no\n002,S1,3,no\n003,S2,nan,no\n")
    colors.write_text(
        "column,type,color\nStage,2,#ABCDEF\nStage,nan,#A9A9AB\nCluster,S1,#FF0000\nCluster,S2,#00FF00\n"
    )

    inputs = read_inputs(matrix, row_clusters, column_clusters, annotations, colors)

    assert inputs.matrix.index.tolist() == ["A", "B"]
    assert inputs.matrix.columns.tolist() == ["003", "001"]
    assert inputs.matrix.loc["A"].tolist() == [6, 4]
    assert inputs.row_split.to_dict() == {"A": "First", "B": "Second"}
    assert inputs.column_split.to_dict() == {"003": "S2", "001": "S1"}
    assert inputs.annotations.columns.tolist() == ["Cluster", "Stage"]
    assert inputs.annotations["Stage"].tolist() == ["nan", "2"]
    assert inputs.annotation_colors["Stage"]["nan"] == "#A9A9AB"

    direct = prepare_expression_inputs(
        pd.DataFrame([[1, 2, 3], [4, 5, 6]], index=["B", "A"], columns=["001", "002", "003"]),
        pd.Series(["First", "Second"], index=["A", "B"], name="Cluster"),
        pd.Series(["S2", "S1"], index=["003", "001"], name="Cluster"),
        pd.DataFrame(
            {"Cluster": ["S1", "S1", "S2"], "Stage": ["2", "3", "nan"], "Unused": ["no"] * 3},
            index=["001", "002", "003"],
        ),
        inputs.annotation_colors,
    )
    pd.testing.assert_frame_equal(direct.matrix, inputs.matrix, check_names=False)
    pd.testing.assert_frame_equal(direct.annotations, inputs.annotations, check_names=False)
    pd.testing.assert_series_equal(direct.row_split, inputs.row_split, check_names=False)
    pd.testing.assert_series_equal(direct.column_split, inputs.column_split, check_names=False)


def test_expression_colors_follow_r_quantiles_and_zero_center():
    from survsig_remastered.expression_heatmap import color_scale

    matrix = pd.DataFrame([[-4.0, -2.0, 0.0, 2.0, 4.0, float("nan")]])
    colors = ("blue", "lightblue", "white", "pink", "red")
    breaks, palette = color_scale(matrix, (1, 50, 99), colors)
    assert breaks == pytest.approx([-3.92, -2.0, 0.0, 2.0, 3.92])
    assert palette == colors

    breaks, palette = color_scale(matrix, (90, 95, 100), colors)
    assert breaks == pytest.approx([-2.0, 0.0, 2.0, 3.2, 4.0])
    assert palette == ("lightblue", "white", "pink", "blue", "red")


def test_repeated_r_color_stops_keep_the_first_matching_color():
    from survsig_remastered.expression_heatmap import color_scale

    matrix = pd.DataFrame([[0, 0, 0, 0, 4]])
    breaks, colors = color_scale(matrix, (1, 50, 99), ("a", "b", "c", "d", "e"))
    assert breaks == pytest.approx([0.0, 3.84])
    assert colors == ("a", "e")


def test_ordering_reuses_only_the_current_expression_revision(monkeypatch):
    import streamlit as st

    from survsig_remastered import heatmap_ordering
    from survsig_remastered.expression_heatmap import (
        ExpressionInputs,
        _expression_order,
    )

    matrix = pd.DataFrame([[2.0, 1.0], [1.0, 3.0]], index=["g1", "g2"], columns=["s1", "s2"])
    inputs = ExpressionInputs(
        matrix, pd.Series("Genes", index=matrix.index),
        pd.Series("Samples", index=matrix.columns), pd.DataFrame(index=matrix.columns), {},
    )
    calls = []
    original = heatmap_ordering.expression_order

    def record(*args):
        calls.append(1)
        return original(*args)

    monkeypatch.setattr(heatmap_ordering, "expression_order", record)
    monkeypatch.setattr(st, "session_state", {})
    first = _expression_order(inputs, ("expression",))
    assert _expression_order(inputs, ("expression",)) is first
    assert len(calls) == 1
    assert _expression_order(inputs, ("revised expression",)) is not first
    assert len(calls) == 2
