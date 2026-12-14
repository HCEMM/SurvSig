import numpy as np
import pandas as pd
import pytest
from scipy.cluster.hierarchy import leaves_list
from scipy.spatial.distance import pdist

from survsig_remastered import heatmap_ordering
from survsig_remastered.heatmap_ordering import expression_order


def test_complexheatmap_parent_and_child_orders_on_both_axes():
    # Oracle: R 4.3.3, ComplexHeatmap 2.18.0, complete/Euclidean, default rotations.
    matrix = pd.DataFrame(
        [
            [2, 1, 0, 7, 4],
            [3, 0, 5, 6, 8],
            [7, 2, 3, 3, 1],
            [4, 1, 8, 0, 9],
            [1, 8, 0, 4, 3],
            [6, 4, 7, 2, 6],
            [8, 3, 2, 1, 0],
        ],
        index=list("abcdefg"),
        columns=list("ABCDE"),
    )
    row_split = pd.Series(["g2", "g1", "g3", "g2", "g1", "g3", "g3"], index=matrix.index)
    column_split = pd.Series(["S2", "S1", "S2", "S3", "S1"], index=matrix.columns)

    order = expression_order(matrix, row_split, column_split)

    assert order.rows.order.tolist() == list("fcgbeda")
    assert order.columns.order.tolist() == list("DEBAC")
    assert list(order.rows.slices) == ["g3", "g1", "g2"]
    assert list(order.columns.slices) == ["S3", "S1", "S2"]
    assert order.rows.parent.original_ids.tolist() == ["g1", "g2", "g3"]
    assert order.rows.parent.ordered_ids.tolist() == ["g3", "g1", "g2"]
    np.testing.assert_allclose(order.rows.parent.linkage[:, 2], [3.93700393700591, 6.87588378157876])
    np.testing.assert_allclose(
        order.columns.parent.linkage[:, 2], [7.41619848709566, 11.3357840487546]
    )
    row_slice = order.rows.slices["g3"]
    assert row_slice.original_ids.tolist() == ["c", "f", "g"]
    assert row_slice.ordered_ids.tolist() == ["f", "c", "g"]
    assert row_slice.original_ids.take(leaves_list(row_slice.linkage)).equals(row_slice.ordered_ids)
    np.testing.assert_allclose(row_slice.linkage[:, 2], [np.sqrt(8), np.sqrt(67)])
    assert order.columns.slices["S3"].linkage.shape == (0, 4)


def test_tied_distances_use_r_merge_sequence_and_branch_rotation():
    matrix = pd.DataFrame(
        [[0, 0], [0, 1], [1, 0], [1, 1], [2, 1], [2, 0]],
        index=list("abcdef"),
        columns=list("AB"),
    )

    rows = expression_order(matrix).rows

    assert rows.order.tolist() == list("efdcba")
    np.testing.assert_allclose(
        rows.slices["Genes"].linkage,
        [[1, 0, 1, 2], [3, 2, 1, 2], [4, 5, 1, 2], [7, 6, np.sqrt(2), 4], [8, 9, np.sqrt(5), 6]],
    )


def test_complete_linkage_uses_first_r_representative_when_scipy_would_merge_other_pair():
    matrix = pd.DataFrame([[3, 0], [1, 0], [2, 3], [0, 1]], index=list("abcd"))

    tree = expression_order(matrix).rows.slices["Genes"]

    assert tree.ordered_ids.tolist() == list("cabd")
    np.testing.assert_allclose(
        tree.linkage,
        [[1, 3, np.sqrt(2), 2], [0, 4, np.sqrt(10), 3], [2, 5, np.sqrt(10), 4]],
    )


def test_parallel_euclidean_distances_preserve_condensed_values_and_ties():
    values = np.random.default_rng(42).normal(size=(41, 79))
    values[32] = values[0]
    values[20] = np.nextafter(values[0], np.inf)
    values[24:27, ::3] *= 1e14
    blocks = (values, np.asfortranarray(values), values[::-2, ::-2])

    for block in blocks:
        expected = pdist(block, metric="euclidean")
        actual = heatmap_ordering._parallel_euclidean_distances(block, workers=4)
        np.testing.assert_array_equal(actual.view(np.uint64), expected.view(np.uint64))


def test_pairwise_missing_measurements_use_r_scaled_euclidean():
    matrix = pd.DataFrame(
        [[0, np.nan, 2], [1, 8, 2], [2, 0, np.nan], [5, 4, 0]],
        index=list("abcd"),
        columns=list("ABC"),
    )

    rows = expression_order(matrix).rows

    assert rows.order.tolist() == list("badc")
    np.testing.assert_allclose(
        rows.slices["Genes"].linkage[:, 2], [np.sqrt(1.5), np.sqrt(37.5), np.sqrt(97.5)]
    )


def test_explicit_factor_levels_and_missing_cluster_label():
    matrix = pd.DataFrame(
        [[0, 1], [1, 2], [2, 3], [3, 4], [4, 5]],
        index=list("abcde"),
        columns=list("AB"),
    )
    split = pd.Series(
        pd.Categorical([None, "z", "B", "NA", "a"], categories=["z", "a", "unused", "NA", "B"]),
        index=matrix.index,
    )

    rows = expression_order(matrix, split, cluster_slices=False).rows

    assert list(rows.slices) == ["z", "a", "NA", "B"]
    assert rows.order.tolist() == ["b", "e", "d", "a", "c"]
    assert rows.parent is None


def test_legacy_cluster_table_order_defines_tied_leaf_order_and_subsets():
    matrix = pd.DataFrame(1.0, index=list("acbd"), columns=list("qw"))
    row_clusters = pd.Series(["one", "one", "one"], index=list("cba"))
    column_clusters = pd.Series(["one", "one"], index=list("wq"))

    order = expression_order(matrix, row_clusters, column_clusters)

    assert order.rows.slices["one"].original_ids.tolist() == list("cba")
    assert order.rows.order.tolist() == list("acb")
    assert order.columns.order.tolist() == list("wq")


def test_release_labels_use_character_levels_when_slice_clustering_is_off():
    matrix = pd.DataFrame([[2, 0], [1, 2], [6, 1]], index=list("abc"), columns=list("XY"))
    row_clusters = pd.Series(["S2", "S1", "S10"], index=matrix.index)

    rows = expression_order(matrix, row_clusters, cluster_slices=False).rows

    assert list(rows.slices) == ["S1", "S10", "S2"]


def test_disjoint_observations_do_not_create_a_nonfinite_dendrogram():
    matrix = pd.DataFrame([[1, np.nan], [np.nan, 1]], index=list("ab"), columns=list("XY"))

    with pytest.raises(ValueError, match="shared"):
        expression_order(matrix)
