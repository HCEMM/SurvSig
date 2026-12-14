from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from threading import Barrier

import numpy as np
import pandas as pd
import pytest

from survsig_remastered import cohort_cache, tcga
from survsig_remastered.cohort import load_cohort


def _mapped(frame):
    array = frame.to_numpy(copy=False)
    while isinstance(array.base, np.ndarray):
        array = array.base
    return isinstance(array, np.memmap)


def _compare(actual, expected):
    assert actual.endpoint == expected.endpoint
    assert actual.subtype_fields == expected.subtype_fields
    for field in ("expression", "annotations", "survival"):
        pd.testing.assert_frame_equal(
            getattr(actual, field), getattr(expected, field), check_exact=True
        )


def test_lung_cache_roundtrip_reuses_scope_and_invalidates_changed_sources(tmp_path):
    source = tmp_path / "source_data"
    source.mkdir()
    expression = source / "rousseaux_mapped.csv"
    expression.write_text("gene,R0,R2,R1\nSYP,2.1,3.8,7.2\nASCL1,7.0,1.3,1.1\n")
    (source / "rousseaux_clinical_anno.csv").write_text(
        "ID,os_surv,os_status,relapse_surv,relapse_status,gender,EMT,NE,NAPY,histology,TNM,T,N,M,SurvSig_Mol.Subtype\n"
        "R0,,,,,NTL,Low,Low,Y,NTL,,NTL,NTL,NTL,\n"
        "R1,40.5,1,29.3,1,F,Low,High,A,SCLC,II,T2,N1,M0,\n"
        "R2,41.5,0,,0,M,High,Low,N,ADC,III,T3,N0,M0,SubtypeA\n"
    )
    cache = tmp_path / "cache"
    cache.mkdir(mode=0o700)
    cohort = "Rousseaux-Mixed(non-NE)"
    old_boot = cache / ("boot-" + "0" * 32)
    old_boot.mkdir(parents=True)
    (old_boot / "obsolete").touch()
    expected = load_cohort(tmp_path, cohort, endpoint="DFI", exclude=True)
    cached = cohort_cache.load_disk_cached_cohort(
        tmp_path, cohort, endpoint="DFI", exclude=True, cache_dir=cache
    )
    _compare(cached, expected)
    assert (old_boot / "obsolete").is_file()
    assert _mapped(cached.expression)
    assert cached.cache_token == cohort_cache.cohort_revision(tmp_path, cohort)
    assert len(list((cache / "sources").rglob("expression.npy"))) == 1

    included = cohort_cache.load_disk_cached_cohort(tmp_path, cohort, exclude=False, cache_dir=cache)
    _compare(included, load_cohort(tmp_path, cohort, exclude=False))
    assert len(list(cache.rglob("expression.npy"))) == 1
    assert included.for_samples(included.expression.columns[:1]).cache_token == cached.cache_token

    previous_revision = cohort_cache.cohort_revision(tmp_path, cohort)
    expression.write_text("gene,R0,R2,R1\nSYP,2.1,3.8,8.2\nASCL1,7.0,1.3,1.1\n")
    assert cohort_cache.cohort_revision(tmp_path, cohort) != previous_revision
    refreshed = cohort_cache.load_disk_cached_cohort(tmp_path, cohort, exclude=False, cache_dir=cache)
    assert refreshed.expression.at["SYP", "R1"] == 8.2
    assert refreshed.cache_token != cached.cache_token


def _tcga_sources(root: Path) -> None:
    prep, source = root / "TCGA_prep", root / "source_data"
    prep.mkdir()
    source.mkdir()
    (prep / "TCGA-CDR_clinical_data.tsv").write_text(
        "bcr_patient_barcode\ttype\tgender\tOS\tOS.time\tPFI\tPFI.time\n"
        "TCGA-AA-0001\tLUAD\tFEMALE\t0\t30.4375\t0\t60.875\n"
        "TCGA-AA-0002\tCHOL\tFEMALE\t1\t60.875\t1\t91.3125\n"
        "TCGA-AA-0003\tLUAD\tMALE\t0\t121.75\t1\t152.1875\n"
    )
    (prep / "TCGAbiolinks_subtypes.tsv").write_text(
        "pan.samplesID\tcancer.type\tSubtype_mRNA\nTCGA-AA-0002-01A\tCHOL\t1\n"
    )
    (source / "tcga_mapped_fillna.csv").write_text(
        "Gene,TCGA-AA-0003,TCGA-AA-0002,TCGA-AA-0001\n"
        "tp53,3,7,0\negfr,1,,7\ncdk1,,3,\nunused,,,\n"
    )


@pytest.mark.parametrize("namespace", ["boot-" + "0" * 32, "sources"])
def test_compatible_legacy_tcga_cache_is_reused_without_copying_data(tmp_path, monkeypatch, namespace):
    _tcga_sources(tmp_path)
    cache = tmp_path / "cache"
    cache.mkdir(mode=0o700)
    previous_directory = cache / namespace
    previous_directory.mkdir(mode=0o700)
    cohort = "TCGA"
    options = {"tumor_types": ("LUAD",), "cache_dir": cache}
    with monkeypatch.context() as legacy:
        legacy.setattr(cohort_cache, "_cache_directory", lambda _: previous_directory)
        legacy.setattr(cohort_cache, "_loader_revisions", lambda: ("prior", ()))
        previous = cohort_cache.load_disk_cached_cohort(tmp_path, cohort, **options)

    def reject_rebuild(*args, **kwargs):
        raise AssertionError("Compatible cache shards should be reused.")

    monkeypatch.setattr(cohort_cache, "_loader_revisions", lambda: ("current", ("prior",)))
    monkeypatch.setattr(cohort_cache, "_write_tcga_shards", reject_rebuild)
    for _ in range(2):
        current = cohort_cache.load_disk_cached_cohort(tmp_path, cohort, **options)
        _compare(current, previous)
    paths = list((cache / "sources").rglob("values.bin"))
    if namespace == "sources":
        assert len(paths) == 2 and paths[0].samefile(paths[1])
    else:
        (original_array,) = previous_directory.rglob("values.bin")
        (persistent_array,) = paths
        assert original_array.samefile(persistent_array)


def test_tcga_source_tables_are_shared_and_invalidated_independently(tmp_path, monkeypatch):
    _tcga_sources(tmp_path)
    cache = tmp_path / "cache"
    monkeypatch.setenv("SURVSIG_COHORT_CACHE_DIR", str(cache))
    expected = load_cohort(tmp_path, "TCGA", endpoint="PFI", tumor_types=("CHOL", "LUAD"))
    reads = []

    def traced(reader):
        def read(path):
            reads.append(path.name)
            return reader(path)

        return read

    monkeypatch.setattr(tcga, "_read_clinical_table", traced(tcga._read_clinical_table))
    monkeypatch.setattr(tcga, "_read_molecular_table", traced(tcga._read_molecular_table))

    assert cohort_cache.disk_cached_tcga_tumor_types(tmp_path) == ("LUAD", "CHOL")
    cohort_cache.load_disk_cached_cohort(tmp_path, "TCGA", tumor_types=("LUAD",))
    actual = cohort_cache.load_disk_cached_cohort(
        tmp_path, "TCGA", endpoint="PFI", tumor_types=("CHOL", "LUAD"),
    )
    _compare(actual, expected)
    clinical, molecular = tcga.tcga_source_paths(tmp_path)[1:3]
    assert reads == [clinical.name, molecular.name]
    assert len(list(cache.rglob("tcga-*.pkl"))) == 2

    molecular.write_text(molecular.read_text().replace("\t1\n", "\tChanged\n"))
    refreshed = cohort_cache.load_disk_cached_cohort(tmp_path, "TCGA", tumor_types=("CHOL", "LUAD"))
    assert reads == [clinical.name, molecular.name, molecular.name]
    assert refreshed.annotations.loc["TCGA-AA-0002", "ST-mRNA"] == "Changed"
    assert refreshed.cache_token != actual.cache_token
    assert len(list(cache.rglob("values.bin"))) == 2


def test_tcga_cache_reuses_one_shard_per_type_preserving_order_and_nan_scope(tmp_path, monkeypatch):
    _tcga_sources(tmp_path)
    cache = tmp_path / "cache"
    original = cohort_cache._write_tcga_shards
    builds = []

    def record(*args, **kwargs):
        builds.append(1)
        return original(*args, **kwargs)

    monkeypatch.setattr(cohort_cache, "_write_tcga_shards", record)
    luad = cohort_cache.load_disk_cached_cohort(tmp_path, "TCGA", tumor_types=("LUAD",), cache_dir=cache)
    _compare(luad, load_cohort(tmp_path, "TCGA", tumor_types=("LUAD",)))
    assert _mapped(luad.expression)
    assert len(builds) == 1

    both = ("CHOL", "LUAD")
    twice = cohort_cache.load_disk_cached_cohort(tmp_path, "TCGA", tumor_types=both, cache_dir=cache)
    _compare(twice, load_cohort(tmp_path, "TCGA", tumor_types=both))
    assert twice.expression.columns.tolist() == ["TCGA-AA-0003", "TCGA-AA-0002", "TCGA-AA-0001"]
    assert twice.expression.index.tolist() == ["TP53", "EGFR", "CDK1"]
    assert len(builds) == 2
    assert len(list(cache.rglob("values.bin"))) == 2

    pfi = cohort_cache.load_disk_cached_cohort(
        tmp_path, "TCGA", endpoint="PFI", tumor_types=both[::-1], cache_dir=cache
    )
    _compare(pfi, load_cohort(tmp_path, "TCGA", endpoint="PFI", tumor_types=both))
    assert len(builds) == 2

    subtype = tmp_path / "TCGA_prep/TCGAbiolinks_subtypes.tsv"
    subtype.write_text(subtype.read_text().replace("\t1\n", "\tChanged\n"))
    altered = cohort_cache.load_disk_cached_cohort(tmp_path, "TCGA", tumor_types=both, cache_dir=cache)
    assert altered.annotations.loc["TCGA-AA-0002", "ST-mRNA"] == "Changed"
    assert len(builds) == 2

    labels = tmp_path / "source_data/name_mapping_tcga.xlsx"
    pd.DataFrame([["Changed", "Mapped"]]).to_excel(labels, header=False, index=False)
    mapped = cohort_cache.load_disk_cached_cohort(tmp_path, "TCGA", tumor_types=both, cache_dir=cache)
    assert mapped.annotations.loc["TCGA-AA-0002", "ST-mRNA"] == "Mapped"
    assert mapped.cache_token != altered.cache_token
    assert len(builds) == 2
    assert len(list(cache.rglob("tcga-labels-*.json"))) == 1


def test_concurrent_tcga_requests_publish_one_copy_and_recover_an_incomplete_shard(
    tmp_path, monkeypatch,
):
    _tcga_sources(tmp_path)
    cache = tmp_path / "cache"
    barrier = Barrier(2)
    original = cohort_cache._write_tcga_shards
    builds = []

    def record(*args, **kwargs):
        builds.append(1)
        return original(*args, **kwargs)

    def read():
        return cohort_cache.load_disk_cached_cohort(
            tmp_path, "TCGA", tumor_types=("LUAD",), cache_dir=cache
        )

    def simultaneous_open():
        barrier.wait(timeout=5)
        return read()

    monkeypatch.setattr(cohort_cache, "_write_tcga_shards", record)
    with ThreadPoolExecutor(max_workers=2) as pool:
        pending = [pool.submit(simultaneous_open) for _ in range(2)]
        results = [job.result(timeout=10) for job in pending]
    _compare(*results)
    assert len(builds) == 1
    expected = load_cohort(tmp_path, "TCGA", tumor_types=("LUAD",))
    _compare(results[0], expected)
    del pending, results

    (values,) = cache.rglob("values.bin")
    values.write_bytes(b"partial")
    _compare(read(), expected)
    assert len(builds) == 2


def test_tcga_metadata_then_partial_shards_preserves_loaded_gene_universe(tmp_path, monkeypatch):
    _tcga_sources(tmp_path)
    cache = tmp_path / "cache"
    monkeypatch.setenv("SURVSIG_COHORT_CACHE_DIR", str(cache))
    monkeypatch.setattr(cohort_cache, "_MAPPED_BYTES", 1)
    tumors = ("LUAD", "CHOL")
    metadata = cohort_cache.load_disk_cached_cohort(tmp_path, "TCGA", tumor_types=tumors, metadata_only=True)
    assert metadata.expression.shape == (0, 3)
    assert not list(cache.rglob("values.bin"))
    expected = load_cohort(tmp_path, "TCGA", tumor_types=tumors)
    pd.testing.assert_frame_equal(metadata.annotations, expected.annotations)
    for indices in ([0], [1, 2], [0, 2], [2, 0, 1]):
        selected = expected.expression.columns.take(indices)
        actual = cohort_cache.selected_tcga_expression(tmp_path, metadata, selected)
        pd.testing.assert_frame_equal(actual, expected.expression.loc[:, selected], check_exact=True)
        assert _mapped(actual) and not actual.to_numpy(copy=False).flags.writeable
    with pytest.raises(ValueError, match="do not match"):
        cohort_cache.selected_tcga_expression(tmp_path, metadata, pd.Index(["missing"]))
    clinical = tcga.tcga_source_paths(tmp_path)[1]
    clinical.write_text(clinical.read_text().replace("FEMALE", "MALE"))
    with pytest.raises(ValueError, match="changed"):
        cohort_cache.selected_tcga_expression(tmp_path, metadata, selected)
