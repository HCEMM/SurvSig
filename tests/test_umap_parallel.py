import numba
import numpy as np
import pytest
from pynndescent.kernels import generate_graph_update_array_batched


def test_parallel_candidate_scoring_keeps_packed_updates_in_serial_order():
    from survsig_remastered.umap_parallel import _score_candidate_rows

    original_threads = numba.get_num_threads()
    if numba.config.NUMBA_NUM_THREADS < 2 or numba.threading_layer() == "workqueue":
        pytest.skip("Numba backend lacks a thread-safe multiworker pool")

    rng = np.random.default_rng(42)
    data = rng.standard_normal((97, 17), dtype=np.float32)
    new = rng.integers(0, len(data), (515, 5), dtype=np.int32)
    old = rng.integers(0, len(data), new.shape, dtype=np.int32)
    new[::3, :2] = -1
    old[::5] = -1
    heap_distances = rng.uniform(5, 65, size=(len(data), 1)).astype(np.float32)
    graph = (np.zeros_like(heap_distances, dtype=np.int32), heap_distances,
             np.zeros_like(heap_distances, dtype=np.uint8))

    expected = np.empty((1, 24_000, 3), dtype=np.float32)
    actual = np.empty_like(expected)
    expected_count = np.zeros(1, dtype=np.int32)
    actual_count = np.zeros_like(expected_count)
    generate_graph_update_array_batched(expected, expected_count, new, old, graph, data, 1, 1)
    _score_candidate_rows(generate_graph_update_array_batched, actual, actual_count, new, old, graph, data, 1, 1)

    np.testing.assert_array_equal(actual_count, expected_count)
    count = int(actual_count[0])
    assert 0 < count < expected.shape[1]
    np.testing.assert_array_equal(actual[0, :count].view(np.uint32), expected[0, :count].view(np.uint32))
    assert numba.get_num_threads() == original_threads
