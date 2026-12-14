from collections.abc import Mapping, Sequence
from dataclasses import dataclass
from pathlib import Path

import numpy as np
import pandas as pd


@dataclass(frozen=True)
class CohortData:
    """Expression and metadata on the same ordered set of expression samples."""

    cohort: str
    expression: pd.DataFrame
    annotations: pd.DataFrame
    survival: pd.DataFrame
    endpoint: str
    subtype_fields: tuple[str, ...]
    cache_token: str | None = None

    def __post_init__(self) -> None:
        samples = self.expression.columns
        if not samples.is_unique or not self.expression.index.is_unique:
            raise ValueError(f"{self.cohort}: expression sample and gene IDs must be unique.")
        if not self.annotations.index.equals(samples):
            raise ValueError(f"{self.cohort}: annotations must follow expression sample order.")
        if not self.survival.index.is_unique or not self.survival.index.isin(samples).all():
            raise ValueError(f"{self.cohort}: survival must have unique expression sample IDs.")
        if list(self.survival.columns) != ["Time", "Status"]:
            raise ValueError(f"{self.cohort}: survival columns must be Time and Status.")
        if not self.survival["Status"].isin([0, 1]).all() or self.survival["Time"].isna().any():
            raise ValueError(f"{self.cohort}: survival requires complete times and binary events.")
        if missing := set(self.subtype_fields).difference(self.annotations.columns):
            raise ValueError(f"{self.cohort}: missing subtype fields {sorted(missing)}.")

    def for_samples(self, samples: pd.Index) -> "CohortData":
        if self.expression.columns.equals(samples):
            return self
        positions = self.expression.columns.get_indexer(samples)
        if (positions < 0).any():
            raise KeyError("The selection contains sample IDs absent from expression.")
        if positions.size and np.all(np.diff(positions) == 1):
            expression = self.expression.iloc[:, positions[0] : positions[-1] + 1]
        else:
            expression = self.expression.iloc[:, positions]
        survival_samples = samples[samples.isin(self.survival.index)]
        return CohortData(
            cohort=self.cohort,
            expression=expression,
            annotations=self.annotations.loc[samples],
            survival=self.survival.loc[survival_samples],
            endpoint=self.endpoint,
            subtype_fields=self.subtype_fields,
            cache_token=self.cache_token,
        )


def load_cohort(
    root: str | Path,
    cohort: str,
    *,
    endpoint: str = "OS",
    exclude: bool = False,
    tumor_types: tuple[str, ...] = (),
) -> CohortData:
    """Load a single lung cohort or a group of selected TCGA tumor types."""
    root = Path(root)
    if cohort == "TCGA":
        from .tcga import load_tcga

        return load_tcga(root, tumor_types, endpoint=endpoint)

    if tumor_types:
        raise ValueError("Tumor type selection is available for TCGA.")
    from .lung import load_lung

    return load_lung(root, cohort, endpoint=endpoint, exclude=exclude)


def subtype_options(values: pd.Series) -> tuple:
    """Return labels in source order, using None for actual missing values."""
    labels = values.dropna().unique().tolist()
    if values.isna().any():
        labels.append(None)
    return tuple(labels)


def select_subtypes(
    data: CohortData,
    selections: Mapping[str, Sequence],
    *,
    mode: str = "OR",
) -> CohortData:
    """Combine categorical selections field by field over expression samples."""
    return data.for_samples(subtype_samples(data, selections, mode=mode))


def subtype_samples(
    data: CohortData, selections: Mapping[str, Sequence], *, mode: str = "OR",
) -> pd.Index:
    """Resolve the same ordered IDs for a preview without slicing the full matrix."""
    if mode not in {"AND", "OR"}:
        raise ValueError("Subtype filter mode must be AND or OR.")

    masks = []
    for field, selected in selections.items():
        if field not in data.subtype_fields:
            raise ValueError(f"Unknown subtype field for {data.cohort}: {field}")
        if not selected:
            continue
        values = data.annotations[field]
        mask = values.isin([value for value in selected if value is not None])
        if None in selected:
            mask |= values.isna()
        masks.append(mask)

    if not masks:
        return data.expression.columns

    matches = pd.concat(masks, axis=1)
    keep = matches.all(axis=1) if mode == "AND" else matches.any(axis=1)
    return data.expression.columns[keep.to_numpy()]
