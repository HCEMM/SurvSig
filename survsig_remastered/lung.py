"""Load the eight prepared SurvSig lung cohorts from local files."""

from dataclasses import dataclass, replace
from pathlib import Path

import numpy as np
import pandas as pd

from .cohort import CohortData


@dataclass(frozen=True)
class _LungSource:
    expression_file: str
    clinical_file: str
    os_columns: tuple[str, str]
    subtype_fields: tuple[str, ...]
    log_expression: bool = False
    subtype_file: str | None = None


@dataclass(frozen=True)
class _StudyMetadata:
    file: str
    header: int = 0
    sample_prefix: str = ""


_STANDARD_OS = ("Survival_months", "Survival_censor")
_SOURCES = {
    "George-SCLC": _LungSource(
        "george_mapped.csv",
        "sclc_ucologne_2015_clinical_data.tsv",
        ("Overall Survival (Months)", "Overall Survival Status"),
        ("NAPY", "NE", "Sex", "Smoker", "UICC", "Ethnicity Category", "EMT"),
        log_expression=True,
        subtype_file="george_sclc_anno.csv",
    ),
    "Anish-SCLC": _LungSource(
        "anish_mapped.csv",
        "Supplementary_table_patient_clinical_characteristics_2021015.xlsx",
        ("Overall survival since diagnosis", "Mortality status"),
        ("NAPY", "NE", "Sex", "Race", "Smoke", "Tumor_Stage", "Disease", "EMT"),
        subtype_file="anish_anno.csv",
    ),
    "Jiang-SCLC": _LungSource(
        "jiang_mapped.csv",
        "Jiang_SCLC_annotation.csv",
        ("Months", "Survival Status"),
        ("NAPY", "NE", "Gender", "Smoke", "UICC stage", "EMT", "Chemotherapy"),
    ),
    "George-LCNEC": _LungSource(
        "lcnec_mapped.csv",
        "LCNEC_George_clinical_anno.csv",
        _STANDARD_OS,
        (
            "NAPY",
            "NE",
            "Gender",
            "Smoke",
            "UICC Stage",
            "EMT",
            "Classification",
            "Molecular_Subtypes",
        ),
        log_expression=True,
    ),
    "Fernandez-Carcinoid": _LungSource(
        "carcinoid_mapped.csv",
        "carcinoid_clinical_anno.csv",
        _STANDARD_OS,
        (
            "NAPY",
            "NE",
            "Gender",
            "Smoke",
            "UICC Stage",
            "EMT",
            "cluster_LNET",
            "cluster_LNEN",
            "Histopathology",
        ),
        log_expression=True,
    ),
    "Alcala-Carcinoid": _LungSource(
        "alcala_mapped.csv",
        "alcala_clinical_anno.csv",
        _STANDARD_OS,
        (
            "NAPY",
            "NE",
            "Gender",
            "Smoke",
            "EMT",
            "Histopathology_simplified",
            "Molecular_clusters",
            "Histopathology",
            "Merged_Mol_clusters",
        ),
    ),
    "Liu-SCLC": _LungSource(
        "liu_mapped.csv",
        "liu_clinical_anno.csv",
        ("Survial.(months)", "Status."),
        (
            "NAPY",
            "NE",
            "Gender",
            "Smoke",
            "TNM_Stage",
            "EMT",
            "Tumor_site",
            "Histologic_type",
        ),
    ),
    "Rousseaux-Mixed(non-NE)": _LungSource(
        "rousseaux_mapped.csv",
        "rousseaux_clinical_anno.csv",
        ("os_surv", "os_status"),
        (
            "NAPY",
            "NE",
            "Gender",
            "EMT",
            "Histology",
            "T_Stage",
            "N",
            "M",
            "TNM",
            "SurvSig_Mol.Subtype",
        ),
    ),
}
LUNG_COHORTS = tuple(_SOURCES)

# Sample-level study sources supplement the prepared clinical tables.
# The Jiang header offset and Liu prefix follow the original preparation.
_STUDY_METADATA = {
    "George-SCLC": (_StudyMetadata("source_data/SCLC_George_annotation.tsv"),),
    "Anish-SCLC": (_StudyMetadata("source_data/Anish_annotation.tsv"),),
    "Jiang-SCLC": (_StudyMetadata("source_data/pgen.1005895.s012.xlsx", header=1),),
    "George-LCNEC": (
        _StudyMetadata("source_data/LCNEC_George_meta.tsv"),
        _StudyMetadata("source_data/Carcinoid_LCNEC_meta.xlsx"),
    ),
    "Fernandez-Carcinoid": (_StudyMetadata("source_data/Carcinoid_meta_FC2014.tsv"),),
    "Alcala-Carcinoid": (
        _StudyMetadata("Carcinoid_Alcala_pan_sample/Sample_annotation.tsv"),
        _StudyMetadata("Carcinoid_Alcala_pan_sample/Carcinoid_LCNEC_meta.xlsx"),
    ),
    "Liu-SCLC": (_StudyMetadata("source_data/liu_anno_clinical.csv", sample_prefix="T"),),
}


def lung_source_paths(root: Path, cohort: str) -> tuple[Path, ...]:
    if cohort not in _SOURCES:
        raise ValueError(f"Unknown lung cohort: {cohort}")
    source = _SOURCES[cohort]
    prepared = [source.expression_file, source.clinical_file]
    if source.subtype_file is not None:
        prepared.append(source.subtype_file)
    return (
        *(root / "source_data" / name for name in prepared),
        *(root / study.file for study in _STUDY_METADATA.get(cohort, ())),
    )

# Display names and the source columns that carry those categories. Other
# source columns are retained but are unsuitable for categorical heatmaps.
LUNG_HEATMAP_ANNOTATIONS = {
    "George-SCLC": {
        "Chemotherapy": "Chemotherapy",
        "Metastatic Site": "Metastatic Site",
        "Biospecimen Acquisition Method": "First Pathologic Diagnosis Biospecimen Acquisition Method Type",
        "M Stage": "M Stage",
        "N Stage": "N Stage",
        "T Stage": "T Stage",
        "Neoadjuvant Chemotherapy": "Neoadjuvant Chemotherapy",
        "Previous Treatment": "Previous Treatment",
        "Radiation Therapy": "Radiation Therapy",
        "Sample Type": "Sample Type",
        "Somatic Status": "Somatic Status",
    },
    "Anish-SCLC": {
        "Trial ATRi": "Trial_ATRi",
        "Trial IO PARPi": "Trial_IO_PARPi",
        "Trial Rochester Nivolumab": "Trial_Rochester_Nivolumab",
        "Platinum Sensitivity": "Platinum sesitivity",
        "Immunotherapy Prior to Biopsy": "Immunotherapy prior to biopsy",
        "Biopsy Timepoint": "Biopsy timepoint",
    },
    "Jiang-SCLC": {
        "TNM Stage": "TNM stage",
        "Collapsed Stage": "Collapsed Stage",
        "Race": "Race",
    },
    "George-LCNEC": {
        "Histological Remarks": "Histological remarks for tumors with mixed histology",
        "Age Class": "Age_class",
        "Sequencing Assay": "WGS/WES",
        "Methylation Array": "Epic 850K",
        "LNEN Cluster": "cluster_LNEN",
    },
    "Fernandez-Carcinoid": {
        "Age Class": "Age_class",
        "Sequencing Assay": "WGS/WES",
        "Methylation Array": "Epic 850K",
        "Professional Exposure": "Professional_exposure",
    },
    "Alcala-Carcinoid": {
        "UICC Stage": "Stage_UICC",
        "Age Class": "Age_class",
        "LNET Cluster": "cluster_LNET",
        "LNEN Cluster": "cluster_LNEN",
        "Histopathology (ML Prediction)": "Histopathology_MachineLearning_prediction",
        "Sequencing Assay": "WGS/WES",
        "Methylation Array": "Epic 850K",
        "Professional Exposure": "Professional_exposure",
    },
    "Liu-SCLC": {
        "Surgery": "Surgery",
        "NSCLC Component": "NSCLC.Component.of.CSCLC",
        "Number of Tumors": "Number.of.tumors",
        "T Stage": "T",
        "N Stage": "N",
        "M Stage": "M",
        "VALSG Stage": "VALSG.stage",
        "Pleural Invasion": "Pleural.invasion",
        "Vessel Invasion": "Vessel.invasion",
        "Nerve Invasion": "Nerve.invasion",
    },
}

_RENAME_FIELDS = {
    "George-SCLC": {"UICC Tumor Stage": "UICC"},
    "Anish-SCLC": {
        "Smoking history": "Smoke",
        "SCLC staging/initial diagnosis ": "Tumor_Stage",
    },
    "Jiang-SCLC": {"chemotherapy-exposed biopsy": "Chemotherapy"},
    "George-LCNEC": {
        "Sex": "Gender",
        "Smoking_Hx": "Smoke",
        "Stage_UICC": "UICC Stage",
    },
    "Fernandez-Carcinoid": {
        "Sex": "Gender",
        "Smoking_status": "Smoke",
        "Stage_UICC": "UICC Stage",
    },
    "Alcala-Carcinoid": {"Sex": "Gender", "Smoking_status": "Smoke"},
    "Liu-SCLC": {
        "Smoking": "Smoke",
        "TNM.Stage": "TNM_Stage",
        "Tumor.site": "Tumor_site",
        "Histologic.type": "Histologic_type",
    },
    "Rousseaux-Mixed(non-NE)": {
        "gender": "Gender",
        "histology": "Histology",
        "T": "T_Stage",
    },
}

# A missing field in an existing annotation row can be a visible category. An
# expression sample absent from the source annotation remains genuinely missing.
_LEGACY_MISSING = {
    "George-SCLC": {
        "Sex": "NA",
        "Smoker": "NA_Smoker",
        "UICC": "NA_UICC",
        "Ethnicity Category": "NA_EC",
    },
    "Anish-SCLC": {
        "Sex": "NA_Sex",
        "Race": "NA_Race",
        "Smoke": "NA_Smoking",
        "Tumor_Stage": "NA",
        "Disease": "NA",
    },
    "George-LCNEC": {
        "UICC Stage": "NA_UICC",
        "Smoke": "NA_Smoke",
        "Molecular_Subtypes": "NA_Mol_ST",
    },
    "Fernandez-Carcinoid": {"UICC Stage": "NA_UICC", "Smoke": "NA_Smoke"},
    "Rousseaux-Mixed(non-NE)": {"TNM": "NTL_TNM", "SurvSig_Mol.Subtype": "non_CARCI"},
}
_STATUS_CODES = {
    "0:LIVING": 0,
    "1:DECEASED": 1,
    "Alive": 0,
    "Dead": 1,
    "alive": 0,
    "dead": 1,
}


def _read_clinical(path: Path) -> pd.DataFrame:
    if path.suffix == ".xlsx":
        clinical = pd.read_excel(path, index_col=2)
    elif path.suffix == ".tsv":
        clinical = pd.read_csv(path, sep="\t", index_col=1)
    else:
        clinical = pd.read_csv(path, index_col=0)
    clinical.index = clinical.index.astype(str)
    return clinical


def _load_annotations(
    clinical: pd.DataFrame,
    source: _LungSource,
    cohort: str,
    data_dir: Path,
) -> pd.DataFrame:
    annotations = clinical.rename(columns=_RENAME_FIELDS[cohort])

    if cohort in ("George-LCNEC", "Fernandez-Carcinoid"):
        subtype_fields = annotations.columns.intersection(source.subtype_fields, sort=False)
        annotations[subtype_fields] = annotations[subtype_fields].astype(object).fillna("NA")
    for field, label in _LEGACY_MISSING.get(cohort, {}).items():
        annotations[field] = (
            annotations[field].astype(object).fillna(label).replace("NA", label)
        )

    if cohort == "George-SCLC":
        former = annotations["Smoker"].str.contains("Former", regex=False, na=False)
        annotations.loc[former, "Smoker"] = "Former"
        annotations["UICC"] = annotations["UICC"].replace(
            {
                "Ib": "IB",
                "Ia": "IA",
                "IIa": "IIA",
                "IIb": "IIB",
                "IIIa": "IIIA",
                "IIIb": "IIIB",
            }
        )
    elif cohort == "Alcala-Carcinoid":
        annotations["Histopathology_simplified"] = annotations[
            "Histopathology_simplified"
        ].replace(
            {
                "Supra_carcinoid": "Supra_carcinoid_HS",
                "Atypical": "Atypical_HS",
                "Typical": "Typical_HS",
            }
        )
        clusters = annotations["Molecular_clusters"].replace(
            {"Supra_carcinoid": "Supra_carcinoid_MC"}
        )
        annotations["Molecular_clusters"] = clusters
        annotations["Merged_Mol_clusters"] = clusters.map(
            {
                "Carcinoid-A2": "A2_mol_clust",
                "LC3": "A2_mol_clust",
                "Carcinoid-A1": "A1_mol_clust",
                "LC1": "A1_mol_clust",
                "Carcinoid-B": "B_mol_clust",
                "LC2": "B_mol_clust",
            }
        ).fillna("Supra_carcinoid_mol_clust")
    elif cohort == "Rousseaux-Mixed(non-NE)":
        for field in ("Gender", "TNM", "T_Stage", "N", "M"):
            annotations[field] = annotations[field].replace("NTL", f"NTL_{field}")

    if source.subtype_file is not None:
        subtype = pd.read_csv(data_dir / source.subtype_file, index_col=0)
        subtype.index = subtype.index.astype(str)
        annotations = annotations.join(
            subtype.loc[:, subtype.columns.difference(annotations.columns, sort=False)],
            how="outer",
            validate="one_to_one",
        )
    return annotations


def _include_study_metadata(
    annotations: pd.DataFrame, root: Path, cohort: str
) -> pd.DataFrame:
    for source in _STUDY_METADATA.get(cohort, ()):
        path = root / source.file
        if not path.is_file():
            continue
        if path.suffix == ".xlsx":
            study = pd.read_excel(path, header=source.header, index_col=0)
        else:
            separator = "\t" if path.suffix == ".tsv" else ","
            study = pd.read_csv(path, sep=separator, index_col=0)

        study.index = source.sample_prefix + study.index.astype(str)
        study = study.loc[study.index.isin(annotations.index)]
        if not study.index.is_unique:
            raise ValueError(f"{cohort}: duplicate sample IDs in {source.file}.")
        new_fields = study.columns.difference(annotations.columns, sort=False)
        annotations = annotations.join(study[new_fields], how="left", validate="one_to_one")
    return annotations


def _load_survival(
    clinical: pd.DataFrame,
    samples: pd.Index,
    cohort: str,
    endpoint_columns: tuple[str, str],
) -> pd.DataFrame:
    survival = clinical.loc[:, list(endpoint_columns)].reindex(samples).dropna()
    survival.columns = ["Time", "Status"]
    time = survival["Time"]
    if cohort == "Liu-SCLC":
        time = (
            time.astype(str)
            .str.split(" (", n=1, regex=False)
            .str[0]
            .str.replace(",", ".", regex=False)
        )
    time = pd.to_numeric(time)
    if cohort in ("George-SCLC", "Anish-SCLC"):
        time = time.astype(int)
    status = pd.to_numeric(
        survival["Status"].map(lambda value: _STATUS_CODES.get(value, value))
    )
    if not status.isin([0, 1]).all():
        raise ValueError(f"Invalid survival event code for {cohort}. Expected 0 or 1.")
    return survival.assign(Time=time, Status=status.astype(int))


def load_lung(
    root: Path, cohort: str, *, endpoint: str = "OS", exclude: bool = True
) -> CohortData:
    """Load a prepared lung cohort under ``root / 'source_data'``.

    Rousseaux supports OS and DFI. Exclusion removes Alcala SRR samples or
    Rousseaux NTL samples and leaves all other cohorts unaffected.
    """
    if cohort not in _SOURCES:
        raise ValueError(f"Unknown lung cohort: {cohort}")
    source = _SOURCES[cohort]
    if endpoint == "OS":
        endpoint_columns = source.os_columns
    elif endpoint == "DFI" and cohort == "Rousseaux-Mixed(non-NE)":
        endpoint_columns = ("relapse_surv", "relapse_status")
    else:
        raise ValueError(f"Unsupported survival endpoint {endpoint} for {cohort}")

    data_dir = Path(root) / "source_data"
    clinical = _read_clinical(data_dir / source.clinical_file)
    expression = pd.read_csv(data_dir / source.expression_file, index_col=0)
    expression.index = expression.index.astype(str).str.upper()
    if cohort == "George-LCNEC":
        expression.columns = expression.columns.str.replace("LCNEC_", "", regex=False)
    if exclude and cohort == "Alcala-Carcinoid":
        expression = expression.loc[:, ~expression.columns.str.startswith("SRR")]
    if exclude and cohort == "Rousseaux-Mixed(non-NE)":
        normal_samples = clinical.index[clinical["histology"].eq("NTL")]
        expression = expression.loc[:, ~expression.columns.isin(normal_samples)]
    if source.log_expression:
        expression = np.log2(expression + 1)

    samples = expression.columns
    annotations = _load_annotations(clinical, source, cohort, data_dir).reindex(samples)
    annotations = _include_study_metadata(annotations, Path(root), cohort)
    return CohortData(
        cohort=cohort,
        expression=expression,
        annotations=annotations,
        survival=_load_survival(clinical, samples, cohort, endpoint_columns),
        endpoint=endpoint,
        subtype_fields=source.subtype_fields,
    )


def lung_with_scope(data: CohortData, *, endpoint: str, exclude: bool) -> CohortData:
    """Derive a view from an unfiltered OS cohort with the source annotations."""
    if endpoint != "OS" and not (
        endpoint == "DFI" and data.cohort == "Rousseaux-Mixed(non-NE)"
    ):
        raise ValueError(f"Unsupported survival endpoint {endpoint} for {data.cohort}")
    samples = data.expression.columns
    if exclude and data.cohort == "Alcala-Carcinoid":
        data = data.for_samples(samples[~samples.str.startswith("SRR")])
    elif exclude and data.cohort == "Rousseaux-Mixed(non-NE)":
        is_normal = data.annotations["Histology"].eq("NTL").fillna(False)
        data = data.for_samples(samples[~is_normal.to_numpy(dtype=bool)])

    if endpoint == "DFI":
        survival = _load_survival(
            data.annotations, data.expression.columns, data.cohort,
            ("relapse_surv", "relapse_status"),
        )
        return replace(data, survival=survival, endpoint=endpoint)
    return data
