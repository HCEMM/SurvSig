import pandas as pd
import pytest

from survsig_remastered.lung import load_lung


def write_lung_sources(tmp_path, expression_name, expression, clinical_name, clinical):
    source = tmp_path / "source_data"
    source.mkdir()
    (source / expression_name).write_text(expression, encoding="utf-8")
    (source / clinical_name).write_text(clinical, encoding="utf-8")
    return source


def test_lcnec_aligns_its_own_labels_to_prefix_stripped_samples(tmp_path):
    write_lung_sources(
        tmp_path,
        "lcnec_mapped.csv",
        "gene,LCNEC_L2,LCNEC_L1,LCNEC_UNMATCHED\nascl1,3,7,0\n",
        "LCNEC_George_clinical_anno.csv",
        "ID,Survival_months,Survival_censor,Sex,Smoking_Hx,Stage_UICC,EMT,NE,NAPY,Classification,Molecular_Subtypes\n"
        "L1,13.5,dead,F,Yes,II,Low,High,A,LCNEC,TypeI\n"
        "L2,20.5,alive,M,,,,Low,N,LCNEC,\n"
        "L3,8,dead,F,Yes,IV,High,Low,Y,LCNEC,TypeII\n",
    )

    cohort = load_lung(tmp_path, "George-LCNEC")

    assert cohort.expression.index.tolist() == ["ASCL1"]
    assert cohort.expression.columns.tolist() == ["L2", "L1", "UNMATCHED"]
    assert cohort.expression.loc["ASCL1"].tolist() == [2.0, 3.0, 0.0]
    assert cohort.annotations.index.tolist() == ["L2", "L1", "UNMATCHED"]
    assert cohort.annotations["Molecular_Subtypes"].iloc[:2].tolist() == [
        "NA_Mol_ST",
        "TypeI",
    ]
    assert pd.isna(cohort.annotations.loc["UNMATCHED", "Molecular_Subtypes"])
    assert cohort.annotations.loc["L2", "UICC Stage"] == "NA_UICC"
    assert cohort.annotations.loc["L2", "Smoke"] == "NA_Smoke"
    assert cohort.survival.index.tolist() == ["L2", "L1"]
    assert cohort.survival["Time"].tolist() == [20.5, 13.5]
    assert cohort.survival["Status"].tolist() == [0, 1]


def test_anish_preserves_source_scaling_and_legacy_integer_time(tmp_path):
    source = tmp_path / "source_data"
    source.mkdir()
    (source / "anish_mapped.csv").write_text(
        "gene,A1,A2\nchga,-0.5,3.8\n", encoding="utf-8"
    )
    (source / "anish_anno.csv").write_text(
        "ID,NAPY,NE,EMT\nA2,N,Low,High\nA1,A,High,Low\n", encoding="utf-8"
    )
    pd.DataFrame(
        {
            "Sample": ["s1", "s2"],
            "Other": ["a", "b"],
            "ID": ["A1", "A2"],
            "Overall survival since diagnosis": [10.8, 2.4],
            "Mortality status": ["Dead", "Alive"],
            "Sex": ["F", "M"],
            "Race": ["White", None],
            "Smoking history": ["Former", None],
            "SCLC staging/initial diagnosis ": ["Limited", "Extensive"],
            "Disease": ["SCLC", "SCLC"],
        }
    ).to_excel(
        source / "Supplementary_table_patient_clinical_characteristics_2021015.xlsx",
        index=False,
    )

    cohort = load_lung(tmp_path, "Anish-SCLC")

    assert cohort.expression.loc["CHGA"].tolist() == [-0.5, 3.8]
    assert cohort.annotations["NAPY"].tolist() == ["A", "N"]
    assert cohort.annotations["Smoke"].tolist() == ["Former", "NA_Smoking"]
    assert cohort.annotations["Tumor_Stage"].tolist() == ["Limited", "Extensive"]
    assert cohort.survival["Time"].tolist() == [10, 2]
    assert cohort.survival["Status"].tolist() == [1, 0]


def test_rousseaux_selects_endpoint_and_excludes_normal_tissue_when_requested(tmp_path):
    write_lung_sources(
        tmp_path,
        "rousseaux_mapped.csv",
        "gene,R1,R2,R0\nsyp,-1.4,0.2,3.1\n",
        "rousseaux_clinical_anno.csv",
        "ID,os_surv,os_status,relapse_surv,relapse_status,gender,EMT,NE,NAPY,histology,TNM,T,N,M,SurvSig_Mol.Subtype\n"
        "R0,,,,,NTL,Low,Low,Y,NTL,,NTL,NTL,NTL,\n"
        "R1,40.5,1,29.3,1,F,Low,High,A,SCLC,II,T2,N1,M0,\n"
        "R2,41.5,0,,0,M,High,Low,N,ADC,III,T3,N0,M0,SubtypeA\n",
    )

    os_all = load_lung(tmp_path, "Rousseaux-Mixed(non-NE)", exclude=False)
    dfi_tumors = load_lung(
        tmp_path, "Rousseaux-Mixed(non-NE)", endpoint="DFI", exclude=True
    )

    assert os_all.expression.columns.tolist() == ["R1", "R2", "R0"]
    assert os_all.annotations.loc["R0", "Gender"] == "NTL_Gender"
    assert os_all.annotations.loc["R0", "TNM"] == "NTL_TNM"
    assert os_all.annotations.loc["R1", "SurvSig_Mol.Subtype"] == "non_CARCI"
    assert os_all.survival["Time"].tolist() == [40.5, 41.5]
    assert dfi_tumors.expression.columns.tolist() == ["R1", "R2"]
    assert dfi_tumors.survival.index.tolist() == ["R1"]
    assert dfi_tumors.survival["Time"].tolist() == [29.3]
    assert dfi_tumors.endpoint == "DFI"


def test_alcala_srr_exclusion_keeps_matching_clinical_and_cluster_labels(tmp_path):
    write_lung_sources(
        tmp_path,
        "alcala_mapped.csv",
        "gene,SRR01,S01,S02\nchga,5,4,3\n",
        "alcala_clinical_anno.csv",
        "ID,Survival_months,Survival_censor,Sex,Smoking_status,EMT,NE,NAPY,Histopathology_simplified,Molecular_clusters,Histopathology\n"
        "SRR01,,,F,Yes,Low,High,A,Atypical,LC3,Carcinoid\n"
        "S01,18.5,dead,M,No,High,Low,N,Supra_carcinoid,Supra_carcinoid,Carcinoid\n"
        "S02,8.5,alive,F,No,Low,High,A,Typical,Carcinoid-A1,Carcinoid\n",
    )

    all_samples = load_lung(tmp_path, "Alcala-Carcinoid", exclude=False)
    filtered = load_lung(tmp_path, "Alcala-Carcinoid")

    assert all_samples.annotations.loc["SRR01", "Merged_Mol_clusters"] == "A2_mol_clust"
    assert filtered.expression.columns.tolist() == ["S01", "S02"]
    assert filtered.annotations["Histopathology_simplified"].tolist() == [
        "Supra_carcinoid_HS",
        "Typical_HS",
    ]
    assert filtered.annotations["Molecular_clusters"].tolist() == [
        "Supra_carcinoid_MC",
        "Carcinoid-A1",
    ]
    assert filtered.annotations["Merged_Mol_clusters"].tolist() == [
        "Supra_carcinoid_mol_clust",
        "A1_mol_clust",
    ]
    assert filtered.survival.index.tolist() == ["S01", "S02"]


@pytest.mark.parametrize(
    ("first_time", "second_time"),
    [('"7,5"', '"10,2 (note)"'), ("7.5", "10.2")],
    ids=["annotated_decimal_comma", "plain_numeric"],
)
def test_liu_preserves_fractional_survival_time(tmp_path, first_time, second_time):
    write_lung_sources(
        tmp_path,
        "liu_mapped.csv",
        "gene,1,2\nsyp,2.1,4.1\n",
        "liu_clinical_anno.csv",
        "ID,Survial.(months),Status.,Gender,Smoking,EMT,NE,NAPY,Tumor.site,Histologic.type,TNM.Stage\n"
        f"2,{second_time},alive,M,No,Low,High,N,Lung,SCLC,II\n"
        f"1,{first_time},dead,F,Yes,High,Low,A,Lung,SCLC,I\n",
    )

    cohort = load_lung(tmp_path, "Liu-SCLC")

    assert cohort.survival.index.tolist() == ["1", "2"]
    assert cohort.survival["Time"].tolist() == [7.5, 10.2]
    assert cohort.survival["Status"].tolist() == [1, 0]
    assert cohort.annotations["TNM_Stage"].tolist() == ["I", "II"]


def test_unsupported_lung_endpoint_rejected_before_io(tmp_path):
    with pytest.raises(ValueError, match="DFI"):
        load_lung(tmp_path, "George-SCLC", endpoint="DFI")
