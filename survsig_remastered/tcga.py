import csv
from collections.abc import Callable
from dataclasses import replace
from pathlib import Path

import numpy as np
import pandas as pd

from .cohort import CohortData

_CLINICAL_FILE = "TCGA_prep/TCGA-CDR_clinical_data.tsv"
_SUBTYPE_FILE = "TCGA_prep/TCGAbiolinks_subtypes.tsv"
_EXPRESSION_FILE = "source_data/tcga_mapped_fillna.csv"
_DISPLAY_MAPPING = "source_data/name_mapping_tcga.xlsx"
_PATIENT_ID = "bcr_patient_barcode"
_ENDPOINTS = {
    "OS": ("OS.time", "OS"),
    "DFI": ("DFI.time", "DFI"),
    "PFI": ("PFI.time", "PFI"),
    "DSS": ("DSS.time", "DSS"),
}
_DAYS_PER_MONTH = 30.4375
_CLINICAL_ALIASES = {
    "gender": "Gender",
    "race": "Race",
    "ajcc_pathologic_tumor_stage": "AJCC Stage",
    "clinical_stage": "Clinical Stage",
    "histological_type": "Hist. Type",
    "histological_grade": "Hist. Grade",
}
# These source fields remain available to the clinical analyses under their
# original names. The heatmap uses separate, human-readable display labels.
TCGA_HEATMAP_ANNOTATIONS = {
    "Menopause Status": "menopause_status",
    "Tumor Status": "tumor_status",
    "New Tumor Event Type": "new_tumor_event_type",
    "New Tumor Event Site": "new_tumor_event_site",
    "Treatment Outcome": "treatment_outcome_first_course",
    "Margin Status": "margin_status",
    "Residual Tumor": "residual_tumor",
}
_NUMBERED_SUBTYPES = (
    "Subtype_mRNA",
    "Subtype_DNAmeth",
    "Subtype_protein",
    "Subtype_miRNA",
    "Subtype_CNA",
    "Subtype_Integrative",
)


def tcga_source_paths(root: Path) -> tuple[Path, ...]:
    return tuple(
        root / name
        for name in (_EXPRESSION_FILE, _CLINICAL_FILE, _SUBTYPE_FILE, _DISPLAY_MAPPING)
    )


def tcga_tumor_types(
    root: Path, *, clinical_reader: Callable[[Path], pd.DataFrame] | None = None,
) -> tuple[str, ...]:
    """List tumor types in CDR order without loading the expression matrix."""
    path = root / _CLINICAL_FILE
    clinical = (
        pd.read_csv(path, sep="\t", usecols=["type"], dtype=str)
        if clinical_reader is None else clinical_reader(path)
    )
    return tuple(clinical["type"].dropna().unique())


def load_tcga(
    root: Path,
    tumor_types: tuple[str, ...],
    *,
    endpoint: str = "OS",
    expression_reader: Callable[[Path, str, pd.Series], pd.DataFrame] | None = None,
    display_mapping_reader: Callable[[Path], dict[str, str]] | None = None,
    clinical_reader: Callable[[Path], pd.DataFrame] | None = None,
    molecular_reader: Callable[[Path], pd.DataFrame] | None = None,
) -> CohortData:
    """Load selected patient columns and their clinical and molecular annotations."""
    endpoint_columns = _endpoint_columns(endpoint)
    if not tumor_types:
        raise ValueError("Select at least one TCGA tumor type.")

    clinical = (clinical_reader or _read_clinical_table)(root / _CLINICAL_FILE)
    if unknown_types := set(tumor_types).difference(clinical["type"]):
        raise ValueError(f"Unknown TCGA tumor types: {', '.join(sorted(unknown_types))}.")
    clinical = clinical.loc[clinical["type"].isin(tumor_types)].dropna(subset=[_PATIENT_ID])
    clinical = clinical.set_index(_PATIENT_ID, drop=False)
    _require_unique_patients(clinical.index, "clinical")

    expression_path = root / _EXPRESSION_FILE
    with expression_path.open(encoding="utf-8-sig", newline="") as handle:
        header = next(csv.reader(handle), [])
    samples = pd.Index(
        [sample for sample in header[1:] if sample in clinical.index],
        name="sample",
    )
    _require_unique_patients(samples, "expression")
    if samples.empty:
        raise ValueError(f"TCGA has no expression samples for {', '.join(tumor_types)}.")
    gene_column = header[0] or "Unnamed: 0"
    clinical = clinical.reindex(samples)
    if expression_reader is None:
        expression = _read_expression(expression_path, gene_column, samples)
    else:
        expression = expression_reader(expression_path, gene_column, clinical["type"])

    annotations = clinical.assign(**{"Cancer Type": clinical["type"]})
    annotations, survival = _apply_endpoint(annotations, endpoint_columns)
    label_map = (display_mapping_reader or _read_display_mapping)(root / _DISPLAY_MAPPING)
    if "clinical_stage" in annotations:
        annotations["clinical_stage"] = annotations["clinical_stage"].str.removeprefix("Stage ")
    subtype_fields = ["Cancer Type"]
    stage_labels = {"IIa": "IIA", "IIb": "IIB", "IVa": "IVA", "IVb": "IVB"}
    for source, alias in _CLINICAL_ALIASES.items():
        if source in annotations:
            labels = annotations[source].replace(stage_labels).replace(label_map)
            annotations[source] = labels
            annotations[alias] = labels
            subtype_fields.append(alias)

    molecular = (molecular_reader or _read_molecular_table)(root / _SUBTYPE_FILE)
    molecular["pan.samplesID"] = molecular["pan.samplesID"].str.strip().str.slice(stop=12)
    molecular = molecular.loc[molecular["pan.samplesID"].isin(samples)].set_index("pan.samplesID")
    _require_unique_patients(molecular.index, "molecular subtype")
    molecular = molecular.drop(columns="cancer.type", errors="ignore")
    for source in molecular.columns:
        alias = source.replace("_", "-").replace("Subtype", "ST")
        if source == alias:
            continue
        labels = molecular[source].replace(label_map)
        if source in _NUMBERED_SUBTYPES:
            numbered = labels.isin(tuple("1234567"))
            labels = labels.mask(numbered, labels + "_" + source.removeprefix("Subtype_"))
        molecular[alias] = labels
        subtype_fields.append(alias)
    annotations = annotations.join(molecular, how="left", validate="one_to_one")

    return CohortData(
        cohort="TCGA",
        expression=expression,
        annotations=annotations,
        survival=survival,
        endpoint=endpoint,
        subtype_fields=tuple(subtype_fields),
    )


def tcga_with_endpoint(data: CohortData, endpoint: str) -> CohortData:
    """Change only the active survival endpoint of an already loaded TCGA selection."""
    if data.endpoint == endpoint:
        return data
    annotations, survival = _apply_endpoint(data.annotations, _endpoint_columns(endpoint))
    return replace(data, annotations=annotations, survival=survival, endpoint=endpoint)


def tcga_available_endpoints(data: CohortData) -> tuple[str, ...]:
    """List the TCGA endpoints with usable outcomes for at least one selected sample."""
    available = []
    for endpoint, columns in _ENDPOINTS.items():
        if not set(columns).issubset(data.annotations.columns):
            continue
        time, event = _endpoint_values(data.annotations, columns)
        if (np.isfinite(time) & time.ge(0) & event.isin([0, 1])).any():
            available.append(endpoint)
    return tuple(available)


def _endpoint_columns(endpoint: str) -> tuple[str, str]:
    if endpoint not in _ENDPOINTS:
        raise ValueError(f"Unknown TCGA endpoint: {endpoint}. Choose from {tuple(_ENDPOINTS)}.")
    return _ENDPOINTS[endpoint]


def _endpoint_values(annotations: pd.DataFrame, columns: tuple[str, str]) -> tuple[pd.Series, pd.Series]:
    time_column, event_column = columns
    time = pd.to_numeric(annotations[time_column], errors="coerce").div(_DAYS_PER_MONTH)
    event = pd.to_numeric(annotations[event_column], errors="coerce")
    return time, event


def _apply_endpoint(
    annotations: pd.DataFrame, columns: tuple[str, str]
) -> tuple[pd.DataFrame, pd.DataFrame]:
    time, event = _endpoint_values(annotations, columns)
    complete = np.isfinite(time) & time.ge(0) & event.notna()
    survival = pd.DataFrame({"Time": time[complete], "Status": event[complete]})
    if not survival["Status"].isin([0, 1]).all():
        raise ValueError(f"TCGA {columns[1]} survival events must be binary.")
    survival["Status"] = survival["Status"].astype("int64")
    return annotations.assign(Time=time, Status=event), survival


def _require_unique_patients(patients: pd.Index, table: str) -> None:
    if not patients.is_unique:
        raise ValueError(f"TCGA {table} table has duplicate patient IDs.")


def _read_clinical_table(path: Path) -> pd.DataFrame:
    dtypes = {**dict.fromkeys(_CLINICAL_ALIASES, "string"), _PATIENT_ID: str, "type": str}
    return pd.read_csv(path, sep="\t", dtype=dtypes)


def _read_molecular_table(path: Path) -> pd.DataFrame:
    return pd.read_csv(path, sep="\t", dtype="string")


def _read_display_mapping(path: Path) -> dict[str, str]:
    if not path.is_file():
        return {}
    labels = pd.read_excel(path, dtype=str, header=None, index_col=0)
    labels = labels.drop_duplicates().dropna(axis=1, how="all")
    if labels.empty:
        return {}
    return labels.iloc[:, 0].dropna().to_dict()


def tcga_expression_parser(gene_column: str, samples: pd.Index) -> dict:
    selected = [gene_column, *samples]
    dtypes = {sample: np.float64 for sample in samples}
    dtypes[gene_column] = str
    return {"usecols": selected, "dtype": dtypes, "index_col": gene_column}


def _read_expression(path: Path, gene_column: str, samples: pd.Index) -> pd.DataFrame:
    parser_options = tcga_expression_parser(gene_column, samples)
    if len(samples) <= 1024:
        raw = pd.read_csv(path, **parser_options)
        values = _scale_expression(raw)
        keep = ~np.isnan(values).all(axis=1)
        scaled = values if keep.all() else values[keep]
        return pd.DataFrame(scaled, index=raw.index[keep].str.upper(), columns=samples)

    # Count gene records without allocating the dense matrix for the PanCancer path.
    gene_count = len(pd.read_csv(path, usecols=[gene_column], dtype=str))
    values = np.empty((gene_count, len(samples)), dtype=np.float64)
    genes = []
    position = 0
    with pd.read_csv(path, chunksize=512, **parser_options) as chunks:
        for chunk in chunks:
            scaled = _scale_expression(chunk)
            keep = ~np.isnan(scaled).all(axis=1)
            included = int(keep.sum())
            values[position : position + included] = scaled if keep.all() else scaled[keep]
            genes.extend(chunk.index[keep].str.upper())
            position += included
    return pd.DataFrame(values[:position], index=pd.Index(genes, name=gene_column), columns=samples)


def _scale_expression(expression: pd.DataFrame) -> np.ndarray:
    values = np.add(expression.to_numpy(dtype=np.float64, copy=False), 1.0)
    with np.errstate(divide="ignore", invalid="ignore"):
        np.log2(values, out=values)
    np.maximum(values, 0.0, out=values)
    return values
