"""Cross-check the repository's citation data against the application surfaces."""

from pathlib import Path

import yaml
from lxml import html

from survsig_remastered.results_export import SURVSIG_DOI


ROOT = Path(__file__).resolve().parents[1]
TITLE = "SurvSig: Harnessing gene expression signatures to uncover heterogeneity in lung neuroendocrine neoplasms"
JOURNAL = "Computational and Structural Biotechnology Journal"
PAPER = "https://doi.org/10.1016/j.csbj.2025.06.010"
PAPER_AUTHORS = [
    ("Kolos", "Nemes"),
    ("Gabriella Mihalekné", "Fűr"),
    ("Alexandra", "Benő"),
    ("Christopher W.", "Schultz"),
    ("Petronella", "Topolcsányi"),
    ("Éva", "Magó"),
    ("Parth", "Desai"),
    ("Nobuyuki", "Takahashi"),
    ("Mirit I.", "Aladjem"),
    ("William", "Reinhold"),
    ("Yves", "Pommier"),
    ("Anish", "Thomas"),
    ("Lorinc S.", "Pongor"),
]


def author_names(record):
    return [(author["given-names"], author["family-names"]) for author in record["authors"]]


def test_software_release_and_authors():
    citation = yaml.safe_load((ROOT / "CITATION.cff").read_text(encoding="utf-8"))
    assert citation["version"] == "2.0.0"
    assert citation["license"] == "GPL-3.0-or-later"
    license_text = (ROOT / "LICENSE").read_text(encoding="utf-8")
    assert "Version 3, 29 June 2007" in license_text
    assert "END OF TERMS AND CONDITIONS" in license_text
    assert "Non-Commercial Use Only" not in license_text
    assert author_names(citation) == [("Kolos", "Nemes"), ("Lőrinc S.", "Pongor")]
    changelog = (ROOT / "CHANGELOG.md").read_text(encoding="utf-8")
    assert changelog.split("## ", 1)[1].splitlines()[0] == (
        f"v{citation['version']} · {citation['date-released']}"
    )


def test_software_and_paper_are_distinct():
    citation = yaml.safe_load((ROOT / "CITATION.cff").read_text(encoding="utf-8"))
    assert citation["cff-version"] == "1.2.0"
    assert citation["type"] == "software" and citation["title"] == "SurvSig"
    assert citation["repository-code"] == "https://github.com/HCEMM/SurvSig"
    assert citation["url"] == "https://survsig.hcemm.eu/"
    assert citation.get("doi") != SURVSIG_DOI
    assert all(item.get("value") != SURVSIG_DOI for item in citation.get("identifiers", []))
    assert f"https://doi.org/{SURVSIG_DOI}" == PAPER
    for term in ("Nemes K", TITLE, JOURNAL, "2025", "27", "2574–2583", PAPER):
        assert term in citation["message"]
        assert term in (ROOT / "README.md").read_text(encoding="utf-8")
    article = citation["preferred-citation"]
    assert article["type"] == "article" and article["doi"] == SURVSIG_DOI
    assert article["title"] == TITLE and article["journal"] == JOURNAL
    assert author_names(article) == PAPER_AUTHORS
    assert int(article["year"]) == 2025 and str(article["volume"]) == "27"
    assert (str(article["start"]), str(article["end"])) == ("2574", "2583")


def test_welcome_and_help_reference_matches_readme():
    template = ROOT / "survsig_remastered/guide/citation.html"
    reference = html.fromstring(template.read_text(encoding="utf-8").format(doi=SURVSIG_DOI))
    paragraph, = reference.xpath('//p[@class="reference"]')
    assert paragraph.xpath(".//a/@href") == [PAPER]
    for term in ("Nemes K", TITLE, "Comput Struct Biotechnol J.", "2025;27:2574–2583"):
        assert term in paragraph.text_content()
    assert PAPER in (ROOT / "CHANGELOG.md").read_text(encoding="utf-8")
