import numpy as np
import pytest
from scipy.cluster.hierarchy import linkage
from scipy.spatial.distance import pdist

from survsig_remastered.legacy_dynamic_tree_cut import cutree_hybrid


@pytest.mark.parametrize(("method", "minimum_size"), [("ward", 2), ("complete", 3)])
def test_dynamic_tree_cut_preserves_legacy_integer_labels(method, minimum_size):
    points = [
        [0, 0], [1, 0], [0, 2], [1, 3],
        [7, 7], [9, 7], [7, 9], [9, 12],
        [13, 1], [15, 2], [16, 3], [14, 5],
    ]
    distances = pdist(points)
    result = cutree_hybrid(
        linkage(distances, method), distances, minClusterSize=minimum_size, verbose=0
    )

    expected_labels = [1, 1, 1, 1, 3, 3, 3, 3, 2, 2, 2, 2]
    np.testing.assert_array_equal(result["labels"], expected_labels)
    assert np.issubdtype(result["labels"].dtype, np.integer)
