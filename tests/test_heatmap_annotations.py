import pandas as pd

from survsig_remastered.analysis_tabs import legacy_views
from survsig_remastered.cohort import CohortData
from survsig_remastered.lung import load_lung


def test_lcnec_original_metadata_is_aligned_and_separate_from_analysis_fields(tmp_path):
    source = tmp_path / "source_data"
    source.mkdir()
    (source / "lcnec_mapped.csv").write_text(
        "gene,LCNEC_L2,LCNEC_L1,LCNEC_UNMATCHED\nascl1,3,7,0\n"
    )
    (source / "LCNEC_George_clinical_anno.csv").write_text(
        "ID,Survival_months,Survival_censor,Sex,Smoking_Hx,Stage_UICC,EMT,NE,NAPY,Classification,Molecular_Subtypes\n"
        "L1,13.5,dead,F,Yes,II,Low,High,A,LCNEC,TypeI\n"
        "L2,20.5,alive,M,No,I,High,Low,N,LCNEC,TypeII\n"
    )
    (source / "LCNEC_George_meta.tsv").write_text(
        "ID\tHistological remarks for tumors with mixed histology\tAge\tClassification\n"
        "L1\tMixed histology\t73\tSource-only label\n"
        "L2\tPure histology\t59\tSource-only label\n"
        "EXTRA\tUnmatched\t91\tSource-only label\n"
    )

    data = load_lung(tmp_path, "George-LCNEC")
    views = legacy_views(data)
    assert data.annotations.index.tolist() == ["L2", "L1", "UNMATCHED"]
    assert data.annotations["Age"].iloc[:2].tolist() == [59, 73]
    assert data.annotations["Survival_months"].iloc[:2].tolist() == [20.5, 13.5]
    assert views.heatmap_annotations["Histological Remarks"].iloc[:2].tolist() == [
        "Pure histology",
        "Mixed histology",
    ]
    assert pd.isna(views.heatmap_annotations.loc["UNMATCHED", "Histological Remarks"])
    assert views.heatmap_annotations["Classification"].iloc[:2].tolist() == ["LCNEC", "LCNEC"]
    assert list(views.annotations) == list(data.subtype_fields)
    assert set(views.annotations) < set(views.heatmap_annotations)
    assert {"Age", "Survival_months", "Survival_censor"}.isdisjoint(views.heatmap_annotations)


def test_liu_original_metadata_uses_existing_t_prefix_join(tmp_path):
    source = tmp_path / "source_data"
    source.mkdir()
    (source / "liu_mapped.csv").write_text("gene,T2,T1\nchga,5,4\n")
    (source / "liu_clinical_anno.csv").write_text(
        "ID,Survial.(months),Status.,Gender,Smoking,TNM.Stage,Tumor.site,Histologic.type,EMT,NE,NAPY\n"
        "T1,10,dead,F,No,I,Lower,Pure,Low,High,A\n"
        "T2,20,alive,M,Yes,II,Upper,Combined,High,Low,N\n"
    )
    (source / "liu_anno_clinical.csv").write_text(
        "ID,Surgery,Number.of.tumors,Sample_ID_V2\n1,Lobectomy,1,ID1\n2,Pneumonectomy,2,ID2\n"
    )

    data = load_lung(tmp_path, "Liu-SCLC")
    tracks = legacy_views(data).heatmap_annotations

    assert tracks["Surgery"].tolist() == ["Pneumonectomy", "Lobectomy"]
    assert tracks["Number of Tumors"].tolist() == [2, 1]
    assert "Sample_ID_V2" not in tracks
    assert "Sample_ID_V2" in data.annotations


def test_tcga_extra_tracks_exclude_high_cardinality_and_preserve_predictor_sources():
    patients = pd.Index([f"patient-{position}" for position in range(41)])
    data = CohortData(
        cohort="TCGA",
        endpoint="OS",
        expression=pd.DataFrame([[1] * 41], columns=patients),
        annotations=pd.DataFrame(
            {
                "bcr_patient_barcode": patients,
                "Cancer Type": ["LUAD"] * 41,
                "Gender": ["Female"] * 41,
                "gender": ["Female"] * 41,
                "OS.time": [365] * 41,
                "menopause_status": ["Post"] * 41,
                "tumor_status": ["WITH TUMOR"] * 41,
                "new_tumor_event_site": [f"site-{position}" for position in range(41)],
            },
            index=patients,
        ),
        survival=pd.DataFrame({"Time": [12.0] * 41, "Status": [0] * 41}, index=patients),
        subtype_fields=("Cancer Type", "Gender"),
    )

    views = legacy_views(data)
    assert list(views.heatmap_annotations) == [
        "Cancer Type",
        "Gender",
        "Menopause Status",
        "Tumor Status",
    ]
    assert "tumor_status" in views.clinical
    assert "OS.time" not in views.clinical
    assert list(views.annotations) == ["Cancer Type", "Gender"]
