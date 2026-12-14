"""Parallel distance scoring for the seeded PyNNDescent build used by UMAP."""

from functools import lru_cache, partial
from importlib.metadata import version
from os import cpu_count

import numba
import numpy as np

from .expression_heatmap import _bind

_MAX_SCORING_WORKERS = 8
_MIN_SCORING_ROWS = 512


def _physical_workers(logical_workers: int, n_rows: int) -> int:
    if logical_workers != 1 or n_rows < _MIN_SCORING_ROWS:
        return 1
    workers = min(_MAX_SCORING_WORKERS, cpu_count() or 1, numba.config.NUMBA_NUM_THREADS)
    # Workqueue cannot safely launch parallel kernels from concurrent app sessions.
    if workers > 1 and numba.threading_layer() == "workqueue":
        return 1
    return workers


def _call_with_workers(kernel, workers, *args):
    previous = numba.get_num_threads()
    numba.set_num_threads(workers)
    try:
        return kernel(*args, workers)
    finally:
        numba.set_num_threads(previous)


def _score_candidate_rows(kernel, updates, counts, new_rows, old_rows, *kernel_args):
    *data, logical_workers = kernel_args
    n_rows, n_new = new_rows.shape
    workers = _physical_workers(logical_workers, n_rows)
    capacity = updates.shape[1] // workers
    # The upstream kernels run contiguous row ranges of this size. Reserve
    # enough room for every new-new and new-old pair in each range.
    rows_per_worker = n_rows // workers + 1
    max_pairs = n_new * (n_new - 1) // 2 + n_new * old_rows.shape[1]
    if workers == 1 or rows_per_worker * max_pairs > capacity:
        return kernel(updates, counts, new_rows, old_rows, *kernel_args)

    sections = updates[0, : workers * capacity].reshape(workers, capacity, updates.shape[-1])
    sizes = np.empty(workers, dtype=counts.dtype)
    _call_with_workers(kernel, workers, sections, sizes, new_rows, old_rows, *data)

    # Restore the original emission order before applying any heap updates.
    # These records contain bit-packed IDs; compaction only copies their bytes.
    offset = 0
    for worker, count in enumerate(sizes):
        if count and offset != worker * capacity:
            np.copyto(updates[0, offset : offset + count], sections[worker, :count])
        offset += count
    counts[0] = offset


def _rescore_neighbor_rows(kernel, indices, *kernel_args):
    *data, logical_workers = kernel_args
    workers = _physical_workers(logical_workers, len(indices))
    if workers == 1:
        return kernel(indices, *kernel_args)
    # Exact rescoring reads the graph and writes independent destination rows.
    return _call_with_workers(kernel, workers, indices, *data)


@lru_cache(maxsize=1)
def _parallel_umap_type():
    from umap import umap_ as umap

    # These are private kernel and buffer contracts of the tested versions.
    if version("umap-learn") != "0.6.0" or version("pynndescent") != "0.8.0":
        return umap.UMAP

    from pynndescent import progressive_build, pynndescent_

    driver = _bind(
        progressive_build.progressive_nn_descent,
        _join_candidates_sqeuclidean=partial(
            _score_candidate_rows, progressive_build._join_candidates_sqeuclidean,
        ),
        generate_graph_update_array_batched=partial(
            _score_candidate_rows, progressive_build.generate_graph_update_array_batched,
        ),
        _rescore_sqeuclidean=partial(_rescore_neighbor_rows, progressive_build._rescore_sqeuclidean),
    )
    descent = _bind(pynndescent_.run_nn_descent, progressive_nn_descent=driver)

    # Bind the overrides to this estimator only. Other UMAP consumers retain
    # the original library functions, including in simultaneous sessions.
    class ParallelScoreNNDescent(pynndescent_.NNDescent):
        __init__ = _bind(pynndescent_.NNDescent.__init__, run_nn_descent=descent)

    neighbors = _bind(umap.nearest_neighbors, NNDescent=ParallelScoreNNDescent)

    class ParallelScoreUMAP(umap.UMAP):
        fit = _bind(umap.UMAP.fit, nearest_neighbors=neighbors)

    return ParallelScoreUMAP


def seeded_umap(*, metric, random_state, **settings):
    if metric == "euclidean" and random_state is not None:
        estimator = _parallel_umap_type()
    else:
        from umap import UMAP

        estimator = UMAP
    return estimator(metric=metric, random_state=random_state, **settings)
