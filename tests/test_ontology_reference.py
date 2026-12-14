"""Small, offline human fixtures for the public builder and read-only index."""

import gzip
import hashlib
import json
import subprocess
import sys
from pathlib import Path

import numpy as np
import pytest

SCRIPT = Path(__file__).resolve().parents[1] / "scripts/build_ontology_reference.py"


def gaf(accession, symbol, term, aspect="P", relation="involved_in", taxon="9606", db="UniProtKB"):
    return (
        "\t".join(
            [
                db,
                accession,
                symbol,
                relation,
                term,
                "PMID:1",
                "IDA",
                "",
                aspect,
                "",
                "",
                "protein",
                f"taxon:{taxon}",
                "20260728",
                "UniProt",
                "",
                "",
            ]
        )
        + "\n"
    )


@pytest.fixture
def source(tmp_path, monkeypatch):
    monkeypatch.setenv("SURVSIG_ONTOLOGY_DIR", str(tmp_path / "cache"))
    (tmp_path / "hgnc.tsv").write_text(
        "symbol\tstatus\tentrez_id\tuniprot_ids\trna_central_id\talias_symbol\n"
        "A\tApproved\t1\tP1|P2\t\tOLD\n"
        "B\tApproved\t2\tP2\t\t\n"
        "C\tApproved\t3\t\tU3\t\n"
        "D\tApproved\t4\tP4\t\t\n"
        "Z\tEntry Withdrawn\t5\tP5\t\t\n"
        "E\tApproved\t\tP6\t\t\n"
        "MULTI\tApproved\t11\t\t\t\n"
        "MULTI\tApproved\t9\t\t\t\n"
    )
    (tmp_path / "basic.obo").write_text("""format-version: 1.2
data-version: releases/2026-07-26

[Term]
id: GO:0000001
name: BP root
namespace: biological_process

[Term]
id: GO:0000002
name: mid
namespace: biological_process
is_a: GO:0000001 ! BP root

[Term]
id: GO:0000003
name: other parent
namespace: biological_process
is_a: GO:0000001

[Term]
id: GO:0000004
name: child
namespace: biological_process
alt_id: GO:0000104
is_a: GO:0000002 ! mid
relationship: part_of GO:0000003 ! other parent
relationship: regulates GO:0000005

[Term]
id: GO:0000005
name: regulated
namespace: biological_process

[Term]
id: GO:0000006
name: removed
namespace: biological_process
is_obsolete: true

[Term]
id: GO:0000007
name: MF
namespace: molecular_function

[Term]
id: GO:0000008
name: CC
namespace: cellular_component

[Typedef]
id: part_of
name: part of
""")
    with gzip.open(tmp_path / "human.gaf.gz", "wt") as out:
        out.write(
            "!gaf-version: 2.2\n!date-generated: 2026-07-28\n"
            "!go-version: http://purl.obolibrary.org/obo/go/releases/2026-07-26/go.owl\n"
        )
        out.write(gaf("P1", "A", "GO:0000104") * 2)
        out.write(gaf("P2", "A", "GO:0000003"))
        out.write(gaf("P4", "D", "GO:0000005", relation="NOT|involved_in"))
        out.write(gaf("P4", "D", "GO:0000005", taxon="10090|taxon:9606"))
        out.write(gaf("P4", "D", "GO:0000006"))
        out.write(gaf("NO", "OLD", "GO:0000005"))
        out.write(gaf("P5", "Z", "GO:0000005"))
        out.write(gaf("CPX-11", "A", "GO:0000005", db="ComplexPortal"))
        out.write(gaf("U3_9606", "C", "GO:0000007", "F", db="RNAcentral"))
        out.write(gaf("NO", "B", "GO:0000008", "C", taxon="9606|taxon:10090"))
    return tmp_path


def build(path, kind="go", *, success=True, extra=(), release="2026-08-05"):
    if kind == "go":
        inputs = ["--gaf", "human.gaf.gz", "--obo", "basic.obo"]
    elif kind == "medicus":
        inputs = ["--gmt", "medicus.gmt"]
    else:
        inputs = ["--tsv", f"{kind}.tsv"]
    result = subprocess.run(
        [
            sys.executable,
            SCRIPT,
            kind,
            "--hgnc",
            "hgnc.tsv",
            "--release",
            release,
            *inputs,
            *extra,
        ],
        cwd=path,
        text=True,
        capture_output=True,
        check=False,
    )
    assert (result.returncode == 0) == success, result.stderr
    return result


def test_go_positive_human_only_with_both_parent_paths_and_exact_identifiers(source):
    build(source)
    from survsig_remastered.ontology_reference import load_reference, reference_revision

    bp, mf, cc = map(load_reference, ("BP", "MF", "CC"))
    assert bp.revision == reference_revision("BP") == cc.revision == mf.revision
    assert "2026-08-05" in bp.release
    assert bp.symbols == {"A": ("1",), "B": ("2",), "C": ("3",), "D": ("4",), "MULTI": ("9", "11")}
    assert bp.symbols is mf.symbols
    assert bp.gene_ids == ("1", "2")
    assert bp.names == ("BP root", "mid", "other parent", "child")
    assert bp.term_ids == ("GO:0000001", "GO:0000002", "GO:0000003", "GO:0000004")
    np.testing.assert_array_equal(bp.matrix.toarray(), [[1, 1], [1, 0], [1, 1], [1, 0]])
    assert mf.gene_ids == ("3",) and mf.names == ("MF",)
    assert cc.gene_ids == ("2",) and cc.names == ("CC",)
    assert load_reference("BP") is bp
    with pytest.raises(TypeError):
        bp.symbols["new"] = ("2",)
    for arr in (bp.matrix.data, bp.matrix.indices, bp.matrix.indptr):
        with pytest.raises(ValueError):
            arr[0] = 3
    manifest = json.loads((source / "cache" / bp.revision / "manifest.json").read_text())
    assert manifest["counts"]["obsolete"] == {"GO:0000006": 1}
    assert manifest["counts"]["negative"] == 1
    assert manifest["taxon"] == 9606
    assert len(manifest["sources"]["hgnc"]["sha256"]) == 64


def test_atomic_update_and_revision_invalidation(source):
    build(source)
    from survsig_remastered.ontology_reference import load_reference, reference_revision

    original = load_reference("BP")
    path = source / "basic.obo"
    correct = path.read_text()
    for broken in (
        correct.replace("2026-07-26", "2026-06-26"),
        correct.replace("is_a: GO:0000002", "is_a: GO:0000004"),
        correct.split("id: GO:0000008")[0],
    ):
        path.write_text(broken)
        build(source, success=False)
        assert reference_revision("BP") == original.revision
        assert load_reference("BP") is original
    path.write_text(correct.replace("BP root", "New name"))
    build(source)
    updated = load_reference("BP")
    assert updated.revision != original.revision
    assert updated.names[0] == "New name" and original.names[0] == "BP root"
    build(source)
    assert reference_revision("BP") == updated.revision
    assert load_reference("BP") is updated


def test_independent_authorized_human_pathway_input(source):
    path = source / "kegg.tsv"
    valid = "pathway_id\tname\tentrez_id\n" + "hsa01234\tExample\t2\n" * 2
    path.write_text(valid)
    build(source, "kegg")
    from survsig_remastered.ontology_reference import load_reference, reference_revision

    kegg = load_reference("KEGG")
    assert kegg.term_ids == ("hsa01234",)
    assert kegg.gene_ids == ("2",)
    assert kegg.matrix.nnz == 1
    with pytest.raises(FileNotFoundError):
        reference_revision("BP")
    with pytest.raises(ValueError):
        load_reference("../../other")
    build(source)
    assert load_reference("KEGG") is kegg
    for extra in ("mmu01234\tMouse\t2", "hsa01234\tConflict\t3", "hsa01234\tExample\tBAD"):
        path.write_text(valid + extra + "\n")
        build(source, "kegg", success=False)
        assert reference_revision("KEGG") == kegg.revision


@pytest.fixture
def medicus(source):
    path = source / "medicus.gmt"
    path.write_text(
        "KEGG_MEDICUS_VARIANT_SAMPLE\thttps://example.invalid/ignore\t11\t3\t11\n"
        "KEGG_MEDICUS_REFERENCE_DEMO_SIGNALING_PATHWAY\tna\t11\t2\t99999\n"
    )
    return path


def test_medicus_snapshot_preserves_source_ids_license_and_version(source, medicus):
    from survsig_remastered.ontology_reference import load_reference, reference_revision

    digest = hashlib.sha256(medicus.read_bytes()).hexdigest()
    url = "https://example.invalid/medicus.gmt"
    pins = ("--gmt-source", url, "--gmt-sha256", digest, "--expected-sets", "2")
    build(source, "medicus", release="demo.1.Hs", extra=pins)
    ref = load_reference("MEDICUS")
    assert ref.release == "demo.1.Hs"
    assert ref.term_ids == ("KEGG_MEDICUS_REFERENCE_DEMO_SIGNALING_PATHWAY", "KEGG_MEDICUS_VARIANT_SAMPLE")
    assert ref.names == ("Reference · DEMO signaling pathway", "Variant · SAMPLE")
    # Preserve the source ID missing from HGNC until the cohort is intersected.
    assert ref.gene_ids == ("2", "3", "11", "99999")
    np.testing.assert_array_equal(ref.matrix.toarray(), [[1, 0, 1, 1], [0, 1, 1, 0]])
    assert not ref.matrix.data.flags.writeable
    with pytest.raises(FileNotFoundError):
        reference_revision("KEGG")
    raw = (source / "cache" / ref.revision / "manifest.json").read_bytes()
    assert hashlib.sha256(raw).hexdigest() == ref.revision
    manifest = json.loads(raw)
    assert manifest["counts"]["duplicate_pairs"] == 1
    assert manifest["aspects"] == {"MEDICUS": {"terms": 2, "genes": 4, "pairs": 5}}
    metadata = dict(ref.metadata)
    assert metadata["Source"] == manifest["sources"]["gmt"]["source"] == url
    assert metadata["GMT_SHA256"] == manifest["sources"]["gmt"]["sha256"] == digest
    assert metadata["GeneSets"] == 2
    assert metadata["License"] == manifest["license"] == "https://creativecommons.org/licenses/by-sa/4.0/"
    assert metadata["Attribution"] == manifest["annotation"]
    assert "Kanehisa Laboratories" in metadata["Attribution"] and "MSigDB" in metadata["Attribution"]
    build(source, "medicus", release="demo.1.Hs", extra=pins)
    assert load_reference("MEDICUS") is ref
    build(source, "medicus", release="demo.2.Hs", extra=pins)
    newer = load_reference("MEDICUS")
    assert newer.revision != ref.revision and newer.release == "demo.2.Hs"
    assert newer.symbols is ref.symbols


def test_medicus_rejects_bad_sources_without_switching_current(source, medicus):
    from survsig_remastered.ontology_reference import load_reference, reference_revision

    valid = medicus.read_bytes()
    build(source, "medicus")
    original = load_reference("MEDICUS")
    truncated = valid.splitlines()[0]
    pin = hashlib.sha256(valid).hexdigest()
    for data, extra, message in (
        (truncated, ("--gmt-sha256", pin), "SHA-256 mismatch"),
        (truncated, ("--expected-sets", "2"), "Expected 2 MEDICUS sets"),
        (valid.replace(b"MEDICUS_", b"LEGACY_"), (), "KEGG_MEDICUS"),
        (valid.replace(b"99999", b"SYMBOL"), (), "Entrez"),
        (valid + b"\xff", (), "UTF-8"),
    ):
        medicus.write_bytes(data)
        failed = build(source, "medicus", success=False, extra=extra)
        assert message in failed.stderr
        assert reference_revision("MEDICUS") == original.revision
        assert load_reference("MEDICUS") is original
    medicus.write_bytes(valid)
    failed = build(source, "medicus", release="  ", success=False)
    assert "Missing release" in failed.stderr
    assert load_reference("MEDICUS") is original


def test_custom_symbol_map_falls_back_to_verified_medicus_without_loading_matrices(source, medicus, monkeypatch):
    from survsig_remastered import ontology_reference as reference

    build(source, "medicus")
    root = source / "cache"
    med_file = root / reference.reference_revision("MEDICUS") / "symbols.json"
    with (source / "hgnc.tsv").open("a") as out:
        out.write("NEW\tApproved\t12\t\t\t\n")
    build(source)
    go_file = root / reference.reference_revision("BP") / "symbols.json"
    monkeypatch.setattr(reference, "_read", lambda *args: pytest.fail("Loaded a pathway matrix"))
    go_digest, go_symbols = reference.symbol_map()
    assert go_digest == hashlib.sha256(go_file.read_bytes()).hexdigest() and go_symbols["NEW"] == ("12",)
    go_file.write_text("{}")
    digest, symbols = reference.symbol_map()
    assert digest == hashlib.sha256(med_file.read_bytes()).hexdigest() != go_digest
    assert "NEW" not in symbols and symbols["MULTI"] == ("9", "11")
    assert reference.symbol_map()[1] is symbols
    med_file.write_text("{}")
    with pytest.raises(ValueError, match="HGNC"):
        reference.symbol_map()


def test_reactome_all_levels_human_entrez_and_independent_updates(source):
    from survsig_remastered.ontology_reference import load_reference, reference_revision

    path = source / "reactome.tsv"
    valid = (
        "1\tR-HSA-10\turl\tParent\tTAS\tHomo sapiens\n"
        "1\tR-HSA-10\turl\tParent \tIEA\tHomo sapiens\n"
        "2\tR-HSA-10\turl\tParent\tTAS\tHomo sapiens\n"
        "2\tR-HSA-11\turl\tChild\tIEA\tHomo sapiens\n"
        "3\tR-MMU-11\turl\tMouse\tIEA\tMus musculus\n"
        "NC_004718.3\tR-HSA-11\turl\tChild\tTAS\tHomo sapiens\n"
    )
    path.write_text(valid)
    build(source, "reactome")
    ref = load_reference("REACTOME")
    assert ref.term_ids == ("R-HSA-10", "R-HSA-11")
    assert ref.names == ("Parent", "Child")
    assert ref.gene_ids == ("1", "2")
    np.testing.assert_array_equal(ref.matrix.toarray(), [[1, 1], [0, 1]])
    assert not ref.matrix.data.flags.writeable
    meta = json.loads((source / "cache" / ref.revision / "manifest.json").read_text())
    assert meta["counts"]["other_taxon"] == meta["counts"]["non_entrez"] == 1
    assert meta["counts"]["duplicate_pairs"] == 1
    assert meta["aspects"]["REACTOME"] == {"terms": 2, "genes": 2, "pairs": 3}
    build(source)
    assert load_reference("BP").symbols is ref.symbols
    assert load_reference("REACTOME") is ref
    for broken in (
        valid.replace("R-HSA-10", "R-MMU-10"), valid.replace("Child", "  "),
        valid.replace("Parent ", "Other"), valid.replace("NC_004718.3", "bad"),
        valid + "truncated\n", valid.splitlines()[4] + "\n",
    ):
        path.write_text(broken)
        build(source, "reactome", success=False)
        assert reference_revision("REACTOME") == ref.revision
    path.write_text(valid.replace("Child", "Renamed"))
    build(source, "reactome")
    assert load_reference("REACTOME").revision != ref.revision
    assert load_reference("REACTOME").names[-1] == "Renamed"


def test_pinned_input_detects_truncation_at_valid_row_boundary(source):
    source_file = source / "hgnc.tsv"
    pin = ("--hgnc-sha256", hashlib.sha256(source_file.read_bytes()).hexdigest())
    build(source, extra=pin)
    from survsig_remastered.ontology_reference import load_reference

    original = load_reference("BP")
    source_file.write_text(source_file.read_text().split("MULTI")[0])
    build(source, extra=pin, success=False)
    assert load_reference("BP") is original


def test_missing_or_damaged_snapshot_cannot_serve_cached_data(source):
    build(source)
    from survsig_remastered.ontology_reference import load_reference, reference_revision

    with pytest.raises(FileNotFoundError):
        load_reference("KEGG")
    bp = load_reference("BP")
    index = source / "cache" / bp.revision / "BP.indices.npy"
    index.write_bytes(b"damaged")
    with pytest.raises(ValueError):
        load_reference("BP")
    index.unlink()
    with pytest.raises(FileNotFoundError):
        reference_revision("BP")
