"""Published study sources for the cohort selectors, guide and export.

Counts describe the expression samples in the distributed SurvSig datasets,
before filtering. They are not study enrollment or survival analysis counts.
"""

from dataclasses import dataclass


@dataclass(frozen=True)
class Study:
    citation: str
    doi: str
    description: str
    samples: int | None = None

    @property
    def url(self):
        return "https://doi.org/" + self.doi

    @property
    def link(self):
        return f"[{self.citation} ↗]({self.url})"

    @property
    def summary(self):
        if self.samples is None:
            return self.description
        return f"{self.description} SurvSig includes {self.samples} expression samples before filtering."


STUDIES = {
    "George-SCLC": Study(
        "George et al. · Nature (2015)", "10.1038/nature14664",
        "Small cell lung cancer (SCLC) from a genomic profiling study of predominantly untreated tumors.", 81,
    ),
    "Anish-SCLC": Study(
        "Lissa et al. · Nat Commun (2022)", "10.1038/s41467-022-29517-9",
        "Metastatic small cell lung cancer with a range of neuroendocrine transcriptional states. "
        "This dataset is called Lissa in the SurvSig publication.", 100,
    ),
    "Jiang-SCLC": Study(
        "Jiang et al. · PLOS Genet (2016)", "10.1371/journal.pgen.1005895",
        "Small cell lung cancer from a Chinese cohort studied by genomic and transcriptomic profiling.", 50,
    ),
    "George-LCNEC": Study(
        "George et al. · Nat Commun (2018)", "10.1038/s41467-018-03099-x",
        "Large-cell neuroendocrine carcinoma of the lung (LCNEC). The study describes two molecular subtypes.", 66,
    ),
    "Fernandez-Carcinoid": Study(
        "Fernandez-Cuesta et al. · Nat Commun (2014)", "10.1038/ncomms4518",
        "Pulmonary carcinoids from a study of alterations in chromatin-remodelling genes.", 65,
    ),
    "Alcala-Carcinoid": Study(
        "Alcala et al. · Nat Commun (2019)", "10.1038/s41467-019-11276-9",
        "Pulmonary carcinoids studied by integrated molecular profiling, including typical, atypical "
        "and supra-carcinoid groups. This dataset shares samples with Fernandez-Carcinoid.", 115,
    ),
    "Liu-SCLC": Study(
        "Liu et al. · Cell (2024)", "10.1016/j.cell.2023.12.004",
        "Small cell lung cancer from the TU-SCLC proteogenomic study, including combined SCLC.", 107,
    ),
    "Rousseaux-Mixed(non-NE)": Study(
        "Rousseaux et al. · Sci Transl Med (2013)", "10.1126/scitranslmed.3005723",
        "Lung microarray dataset GSE30219. It includes both neuroendocrine and other lung tumors "
        "as well as 14 non-tumoral lung samples. Use Histology to select a group.", 307,
    ),
    "TCGA": Study(
        "TCGA Research Network · Nat Genet (2013)", "10.1038/ng.2764",
        "The Cancer Genome Atlas (TCGA) provides tumor expression data across 33 cancer types. "
        "Choose a single cancer type or use PanCancer to combine selected types.",
    ),
}
CDR = Study(
    "Liu et al. · Cell (2018)", "10.1016/j.cell.2018.02.052",
    "The TCGA Clinical Data Resource (TCGA-CDR) supplies overall survival (OS), disease-specific "
    "survival (DSS), disease-free interval (DFI) and progression-free interval (PFI) where available.",
)
GDC = "https://gdc.cancer.gov/about-data/publications/pancanatlas"
ABBREVIATIONS = "https://gdc.cancer.gov/resources-tcga-users/tcga-code-tables/tcga-study-abbreviations"
COLLECTION_HELP = (
    "Choose **Neuroendocrine Lung Neoplasms** for eight lung datasets covering SCLC, LCNEC, "
    "pulmonary carcinoids and a mixed lung cohort. Choose **TCGA** for 33 cancer types. "
    "Find the studies under **Help → Datasets & demo → Cohort descriptions and references**."
)


def cohort_help(name):
    study = STUDIES.get(name)
    if study is None:
        return COLLECTION_HELP
    text = f"**{name}**\n\n{study.summary}\n\n{study.link}"
    if name == "TCGA":
        text += f"\n\n[PanCanAtlas data]({GDC}) · [Cancer type codes]({ABBREVIATIONS})"
    return text


def guide_references():
    return [
        {"name": name, "description": study.summary, "citation": study.citation, "url": study.url}
        for name, study in (*STUDIES.items(), ("TCGA-CDR", CDR))
    ]
