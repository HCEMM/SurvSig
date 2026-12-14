import pandas as pd
import pytest


@pytest.fixture
def cohort():
    from survsig_remastered.cohort import CohortData

    return CohortData(
        cohort="TCGA",
        endpoint="PFI",
        expression=pd.DataFrame([[2.0, 7.0, 3.0]], index=["TP53"], columns=["P3", "P1", "P2"]),
        annotations=pd.DataFrame(
            {"Stage": ["I", "II", None], "Subtype": ["II", "A", "A"]},
            index=["P3", "P1", "P2"],
        ),
        survival=pd.DataFrame({"Time": [10.0, 12.0], "Status": [1, 0]}, index=["P3", "P1"]),
        subtype_fields=("Stage", "Subtype"),
    )


def test_global_filter_intersects_fields_and_preserves_expression_order(cohort):
    from survsig_remastered.cohort import select_subtypes

    result = select_subtypes(cohort, {"Stage": ["II", None], "Subtype": ["A"]}, mode="AND")

    assert result.expression.columns.tolist() == ["P1", "P2"]
    assert result.annotations.index.tolist() == ["P1", "P2"]
    assert result.survival.index.tolist() == ["P1"]
    assert result.survival.loc["P1", "Status"] == 0


def test_or_does_not_match_the_same_label_in_another_field(cohort):
    from survsig_remastered.cohort import select_subtypes

    result = select_subtypes(cohort, {"Stage": ["II"]}, mode="OR")
    assert result.expression.columns.tolist() == ["P1"]


def test_no_filter_uses_whole_cohort_but_no_match_stays_empty(cohort):
    from survsig_remastered.cohort import select_subtypes

    unchanged = select_subtypes(cohort, {"Stage": []}, mode="OR")
    empty = select_subtypes(cohort, {"Stage": ["III"]}, mode="AND")

    assert unchanged is cohort
    assert empty.expression.shape == (1, 0)
    assert empty.annotations.empty and empty.survival.empty


def test_missing_annotations_can_be_selected_as_a_value(cohort):
    from survsig_remastered.cohort import select_subtypes, subtype_options

    assert subtype_options(cohort.annotations["Stage"]) == ("I", "II", None)
    assert select_subtypes(cohort, {"Stage": [None]}, mode="OR").expression.columns.tolist() == ["P2"]


def test_tumor_type_picker_includes_all_types_for_pancancer_and_one_for_individual_types():
    from survsig_remastered.selection import tumor_type_defaults

    assert tumor_type_defaults("PanCancer", ("LUAD", "LUSC", "ACC")) == ("LUAD", "LUSC", "ACC")
    assert tumor_type_defaults("LUSC", ("LUAD", "LUSC", "ACC")) == ("LUSC",)
