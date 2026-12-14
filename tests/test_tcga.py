from pathlib import Path

import pandas as pd
import pytest

from survsig_remastered.tcga import (
    load_tcga,
    tcga_available_endpoints,
    tcga_tumor_types,
    tcga_with_endpoint,
)

PATIENTS = ("TCGA-AA-0001", "TCGA-AA-0002", "TCGA-AA-0003", "TCGA-AA-0004")


@pytest.fixture
def tcga_root(tmp_path: Path) -> Path:
    first, second, third, fourth = PATIENTS
    prep = tmp_path / "TCGA_prep"
    prep.mkdir()
    source = tmp_path / "source_data"
    source.mkdir()
    (prep / "TCGA-CDR_clinical_data.tsv").write_text(
        "bcr_patient_barcode\ttype\tgender\tclinical_stage\tOS\tOS.time\t"
        "DSS\tDSS.time\tDFI\tDFI.time\tPFI\tPFI.time\n"
        f"{first}\tLUAD\tFEMALE\tStage IIa\t0\t30.4375\t0\t60.875\t0\t91.3125\t1\t121.75\n"
        f"{second}\tBRCA\tMALE\tStage IVb\t1\t60.875\t0\t91.3125\t1\t121.75\t0\t152.1875\n"
        f"{third}\tLUAD\tMALE\t\t1\t60.875\t1\t91.3125\t1\t121.75\t0\t\n"
        f"{fourth}\tTHYM\tFEMALE\tStage I\t1\t60.875\t0\t60.875\t0\t60.875\t0\t60.875\n"
    )
    (prep / "TCGAbiolinks_subtypes.tsv").write_text(
        "pan.samplesID\tcancer.type\tSubtype_mRNA\tSubtype_other\n"
        f"{first}-01A\tLUAD\t1\tOriginal group\n"
        f"{third}-01A\tLUAD\tClass B\t\n"
    )
    (source / "tcga_mapped_fillna.csv").write_text(
        f"Gene,{third},{second},{first}\n"
        "tp53,3,ignored,0\n"
        "egfr,-0.5,ignored,7\n"
        "blank,,ignored,\n"
    )
    return tmp_path


def test_tumor_choices_use_clinical_source_order_without_expression(tcga_root):
    (tcga_root / "source_data/tcga_mapped_fillna.csv").unlink()

    assert tcga_tumor_types(tcga_root) == ("LUAD", "BRCA", "THYM")


def test_expression_loads_selected_original_columns_and_legacy_scaling(tcga_root):
    first, _, third, _ = PATIENTS

    data = load_tcga(tcga_root, ("LUAD",))

    assert data.expression.columns.tolist() == [third, first]
    assert data.expression.index.tolist() == ["TP53", "EGFR"]
    assert data.expression.to_numpy().tolist() == [[2.0, 0.0], [0.0, 3.0]]


def test_annotations_keep_first_subtype_and_clinical_fields(tcga_root):
    first, _, third, _ = PATIENTS

    data = load_tcga(tcga_root, ("LUAD",))

    assert data.annotations.index.tolist() == [third, first]
    assert data.annotations["Cancer Type"].tolist() == ["LUAD", "LUAD"]
    assert data.annotations.loc[first, "gender"] == "FEMALE"
    assert data.annotations.loc[first, "Clinical Stage"] == "IIA"
    assert data.annotations.loc[first, "ST-mRNA"] == "1_mRNA"
    assert data.annotations.loc[first, "ST-other"] == "Original group"
    assert {"Cancer Type", "Gender", "Clinical Stage", "ST-mRNA", "ST-other"} <= set(
        data.subtype_fields
    )


def test_missing_molecular_field_stays_missing_after_label_mapping(tcga_root):
    first, second, third, _ = PATIENTS
    molecular = tcga_root / "TCGA_prep/TCGAbiolinks_subtypes.tsv"
    molecular.write_text(
        "pan.samplesID\tcancer.type\tSubtype_mRNA\tSubtype_DNAmeth\n"
        f"{first}-01A\tLUAD\t1\t\n"
        f"{third}-01A\tLUAD\tClass B\t\n"
        f"{second}-01A\tBRCA\tClass C\t1\n"
    )
    pd.DataFrame([["Class B", "B"]]).to_excel(
        tcga_root / "source_data/name_mapping_tcga.xlsx", header=False, index=False
    )

    data = load_tcga(tcga_root, ("LUAD",))

    assert data.annotations["ST-DNAmeth"].isna().all()
    assert data.annotations.loc[third, "ST-mRNA"] == "B"


@pytest.mark.parametrize(
    ("endpoint", "first_patient_time_and_status"),
    [("OS", [1.0, 0]), ("DSS", [2.0, 0]), ("DFI", [3.0, 0]), ("PFI", [4.0, 1])],
)
def test_survival_uses_duration_and_event_from_each_endpoint(
    tcga_root, endpoint, first_patient_time_and_status
):
    first, _, third, _ = PATIENTS

    data = load_tcga(tcga_root, ("LUAD",), endpoint=endpoint)

    assert data.endpoint == endpoint
    assert data.survival.columns.tolist() == ["Time", "Status"]
    assert data.survival.loc[first].tolist() == first_patient_time_and_status
    assert (third in data.survival.index) == (endpoint != "PFI")


def test_tcga_endpoint_switch_reuses_expression_and_clinical_data_without_files(tcga_root):
    first, _, third, _ = PATIENTS
    original = load_tcga(tcga_root, ("LUAD",), endpoint="OS")
    for source_file in tcga_root.glob("*/*"):
        source_file.unlink()

    updated = tcga_with_endpoint(original, "PFI")

    assert updated.expression is original.expression
    assert updated.endpoint == "PFI"
    assert updated.survival.index.tolist() == [first]
    assert updated.survival.loc[first].tolist() == [4.0, 1]
    assert pd.isna(updated.annotations.loc[third, "Time"])
    assert updated.annotations.loc[first, ["Time", "Status"]].tolist() == [4.0, 1]
    pd.testing.assert_frame_equal(
        updated.annotations.drop(columns=["Time", "Status"]),
        original.annotations.drop(columns=["Time", "Status"]),
    )
    assert original.annotations.loc[first, ["Time", "Status"]].tolist() == [1.0, 0]
    assert updated.subtype_fields == original.subtype_fields

    back_to_os = tcga_with_endpoint(updated, "OS")
    pd.testing.assert_frame_equal(back_to_os.survival, original.survival)


def test_requesting_same_tcga_endpoint_returns_original_data(tcga_root):
    original = load_tcga(tcga_root, ("LUAD",), endpoint="DSS")

    assert tcga_with_endpoint(original, "DSS") is original


def test_available_endpoints_are_based_on_complete_rows_in_legacy_order(tcga_root):
    data = load_tcga(tcga_root, ("LUAD",))

    assert tcga_available_endpoints(data) == ("OS", "DFI", "PFI", "DSS")


@pytest.mark.parametrize("keep_os", [True, False])
def test_available_endpoints_omit_absent_and_incomplete_endpoints(tcga_root, keep_os):
    path = tcga_root / "TCGA_prep/TCGA-CDR_clinical_data.tsv"
    clinical = pd.read_csv(path, sep="\t").drop(columns=["DSS", "DSS.time"])
    clinical["DFI.time"] = None
    clinical["PFI"] = None
    if not keep_os:
        clinical["OS.time"] = None
    clinical.to_csv(path, sep="\t", index=False)

    data = load_tcga(tcga_root, ("LUAD",))

    assert tcga_available_endpoints(data) == (("OS",) if keep_os else ())


def test_duplicate_molecular_patient_keys_raise_instead_of_multiplying_rows(tcga_root):
    first, *_ = PATIENTS
    with (tcga_root / "TCGA_prep/TCGAbiolinks_subtypes.tsv").open("a") as handle:
        handle.write(f"{first}-02A\tLUAD\tOther group\t\n")

    with pytest.raises(ValueError, match="duplicate.*patient"):
        load_tcga(tcga_root, ("LUAD",))


def test_duplicate_clinical_patient_keys_raise_instead_of_multiplying_rows(tcga_root):
    path = tcga_root / "TCGA_prep/TCGA-CDR_clinical_data.tsv"
    rows = path.read_text().splitlines()
    path.write_text("\n".join([*rows, rows[1]]) + "\n")

    with pytest.raises(ValueError, match="duplicate.*patient"):
        load_tcga(tcga_root, ("LUAD",))


def test_known_tumor_without_expression_reports_empty_selection(tcga_root):
    with pytest.raises(ValueError, match="no expression"):
        load_tcga(tcga_root, ("THYM",))


def test_wide_selection_keeps_source_order_and_skips_empty_gene_rows(tcga_root):
    patients = [f"TCGA-CC-{number:04d}" for number in range(1100)]
    clinical = pd.DataFrame(
        {
            "bcr_patient_barcode": patients,
            "type": ["LUAD"] * 550 + ["BRCA"] * 550,
            "OS": 0,
            "OS.time": 30.4375,
        }
    )
    clinical.to_csv(tcga_root / "TCGA_prep/TCGA-CDR_clinical_data.tsv", sep="\t", index=False)
    expression = pd.DataFrame(
        [[3, None, 7] for _ in patients], index=patients, columns=["tP53", "empty", "egfr"]
    ).T
    expression[patients[::-1]].to_csv(tcga_root / "source_data/tcga_mapped_fillna.csv")

    data = load_tcga(tcga_root, ("LUAD", "BRCA"))

    assert data.expression.columns.tolist() == patients[::-1]
    assert data.expression.index.tolist() == ["TP53", "EGFR"]
    assert data.expression.iloc[:, 0].tolist() == [2.0, 3.0]
    assert data.annotations.index.equals(data.expression.columns)
