import numpy as np
import pandas as pd
import pytest

from survsig_remastered import gene_subset


@pytest.mark.parametrize("complete", [False, True])
def test_gene_subset_disk_and_ram_match_and_invalidate(tmp_path, monkeypatch, complete):
    monkeypatch.setattr(gene_subset.st, "session_state", {})
    monkeypatch.setattr(gene_subset, "_MMAP_MIN_BYTES", 1)
    expression = pd.DataFrame(
        [[4.0, np.nan, np.nan], [np.nan, np.nan, np.nan], [2.0, 3.0, np.nan]],
        index=pd.Index(["ASCL1", "NEUROD1", "TP53"], name="Hugo_Symbol"),
        columns=pd.Index(["001", "022", "035"], name="Samples"), dtype=np.float32,
    )
    genes = ["TP53", "ASCL1", "NEUROD1"]
    result = gene_subset.cached_gene_subset(
        expression, genes, token="v1", directory=tmp_path, complete=complete,
    )
    pd.testing.assert_frame_equal(result, gene_subset.subset_expression(expression, genes, complete=complete))
    assert not result.to_numpy(copy=False).flags.writeable
    assert (tmp_path / ".gene-subset-active.npy").is_file()
    assert gene_subset.cached_gene_subset(
        expression, reversed(genes), token="v1", directory=tmp_path, complete=complete,
    ) is result

    updated = gene_subset.cached_gene_subset(
        expression * 3, genes, token="v2", directory=tmp_path, complete=complete,
    )
    pd.testing.assert_frame_equal(updated, result * 3)
    gene_subset.clear_gene_subset()
    assert not list(tmp_path.iterdir())


@pytest.mark.parametrize("mapped", [False, True])
def test_partial_samples_stay_and_unmeasured_axes_leave_the_list_only(tmp_path, monkeypatch, mapped):
    monkeypatch.setattr(gene_subset.st, "session_state", {})
    monkeypatch.setattr(gene_subset, "_MMAP_MIN_BYTES", 1 if mapped else 10**6)
    monkeypatch.setattr(gene_subset, "_CHUNK_BYTES", 1)
    expression = pd.DataFrame(
        [[0., np.inf, np.nan, np.nan, 2.], [np.nan, 3., -np.inf, np.nan, 4.],
         [np.nan, np.nan, np.inf, np.nan, np.nan], [1., 2., 3., 4., 5.]],
        index=["A", "B", "absent", "outside"], columns=["zero", "partial", "inf", "empty", "last"],
    )
    before = expression.copy()
    genes = ["absent", "B", "A"]
    selected = gene_subset.cached_gene_subset(
        expression, genes, token="finite", directory=tmp_path, complete=False,
    )
    pd.testing.assert_frame_equal(selected, expression.loc[["A", "B"], ["zero", "partial", "last"]])
    assert (tmp_path / ".gene-subset-active.npy").exists() is mapped
    pd.testing.assert_frame_equal(expression, before)

    empty = gene_subset.cached_gene_subset(
        expression, ["absent"], token="finite", directory=tmp_path, complete=False,
    )
    assert empty.shape == (0, 0)
    assert not list(tmp_path.iterdir())


def test_switching_from_complete_to_partial_retains_the_ninth_sample(tmp_path, monkeypatch):
    from survsig_remastered.clustering_preprocess import clustering_inputs

    monkeypatch.setattr(gene_subset.st, "session_state", {})
    expression = pd.DataFrame([np.arange(9.), np.arange(9.)], index=["A", "B"])
    expression.loc["B", 3] = np.nan
    options = {"token": "same", "directory": tmp_path}
    strict = gene_subset.cached_gene_subset(expression, expression.index, complete=True, **options)
    selected = gene_subset.cached_gene_subset(expression, expression.index, complete=False, **options)
    assert strict.shape == (2, 8)
    pd.testing.assert_frame_equal(selected, expression)
    _, clustering, _ = clustering_inputs(selected, True, True)
    assert clustering.index.tolist() == ["A"]
    assert clustering.columns.equals(expression.columns)


@pytest.mark.parametrize("mapped", [True, False])
def test_finder_reference_retains_all_sample_ids_across_sparse_candidates(mapped, tmp_path, monkeypatch):
    monkeypatch.setattr(gene_subset.st, "session_state", {})
    monkeypatch.setattr(gene_subset, "_MMAP_MIN_BYTES", 1 if mapped else 10**6)
    data = pd.DataFrame([[2., np.nan, 0.], [np.nan, np.inf, np.nan]], index=["A", "B"])
    options = {"directory": tmp_path, "token": "version", "complete": False}
    reference = gene_subset.cached_gene_subset(data, data.index, slot="finder-candidates", **options)
    pd.testing.assert_frame_equal(reference, data.loc[["A"]])
    active = gene_subset.cached_gene_subset(data, data.index, **options)
    pd.testing.assert_frame_equal(active, data.loc[["A"], [0, 2]])


def test_finder_subset_respects_changed_reference_gene_order(tmp_path, monkeypatch):
    monkeypatch.setattr(gene_subset.st, "session_state", {})
    data = pd.DataFrame([[2., 4.], [1., 3.]], index=["A", "B"])
    args = {"directory": tmp_path, "token": "version", "complete": False, "slot": "finder-candidates"}
    original = gene_subset.cached_gene_subset(data, data.index, **args)
    reordered = gene_subset.cached_gene_subset(data.iloc[::-1], data.index, **args)
    pd.testing.assert_frame_equal(original.iloc[::-1], reordered)
