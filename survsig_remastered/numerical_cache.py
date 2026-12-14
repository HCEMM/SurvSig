"""Bounded per-session memoization for clustering estimators."""

from collections import OrderedDict
from functools import wraps
from hashlib import sha256
from inspect import signature
from pickle import dumps, loads
from time import monotonic
from weakref import ref

import numpy as np
import pandas as pd
import streamlit as st
from streamlit.runtime.scriptrunner import get_script_run_ctx

from .cache_policy import ML_CACHE_TTL_SECONDS


def immutable_frame(frame: pd.DataFrame, *, copy_values: bool = True) -> pd.DataFrame:
    """Freeze a copy, or reuse storage already owned by the caller."""
    values = frame.to_numpy(copy=False)
    if copy_values:
        values = values.copy(order="K")
    values.setflags(write=False)
    return pd.DataFrame(values, index=frame.index, columns=frame.columns, copy=False)


def _layout(frame: pd.DataFrame) -> tuple | None:
    values = frame.to_numpy(copy=False)
    if values.flags.writeable or values.flags.owndata:
        return None
    return (values.ctypes.data, values.shape, values.strides, values.dtype.str,
            id(frame.index), id(frame.columns))


def _content_key(matrix) -> tuple:
    """Use full values and axis metadata for matrices outside a prepared snapshot."""
    values = np.asarray(matrix)
    if values.dtype.hasobject:
        return (sha256(dumps(matrix, protocol=5)).digest(),)
    digest = sha256(memoryview(np.ascontiguousarray(values).reshape(-1)).cast("B"))
    if isinstance(matrix, pd.DataFrame):
        digest.update(dumps((matrix.index, matrix.columns, tuple(matrix.dtypes)), protocol=5))
    return type(matrix), values.shape, values.dtype.str, digest.digest()


class NumericalCache:
    def __init__(self, *, max_bytes: int = 256 * 1024**2, max_entries: int = 16):
        self.max_bytes = max_bytes
        self.max_entries = max_entries
        self.size = 0
        self.cache = OrderedDict()
        self.inputs = ()
        self.layouts = {}
        self.results = {}
        # A stochastic NMF fit must survive eviction of unrelated projections.
        # Only one active fit per session. Its large matrix lives on disk.
        self.active_consensus = None

    def register_inputs(self, *frames: pd.DataFrame) -> None:
        self.results.clear()
        if len(frames) == len(self.inputs) and all(
            new is old() for new, old in zip(frames, self.inputs, strict=True)
        ):
            return
        # Registering the shifted NMF input later must not invalidate the
        # already prepared unshifted matrix used by the other axis.
        previous, layouts = self.inputs, self.layouts
        self.inputs = tuple(ref(frame) for frame in frames)
        self.layouts = {}
        for frame in frames:
            retained = any(owner() is frame for owner in previous)
            for oriented in (frame, frame.T):
                if layout := _layout(oriented):
                    self.layouts[layout] = layouts.get(layout, object()) if retained else object()
        if self.active_consensus is not None and not any(
            owner() is frame for owner in previous for frame in frames
        ):
            self.active_consensus = None

    def matrix_key(self, matrix):
        tracked = self.results.get(id(matrix))
        if tracked and tracked[0]() is matrix and (
            not isinstance(matrix, pd.DataFrame) or tracked[2] == _layout(matrix)
        ):
            return tracked[1]
        if (
            isinstance(matrix, pd.DataFrame)
            and (layout := self.layouts.get(_layout(matrix)))
            and all(owned() is not None for owned in self.inputs)
        ):
            return layout
        return _content_key(matrix)

    def _discard(self, key):
        _, size, _, _, _ = self.cache.pop(key)
        self.size -= size

    def prune_expired(self) -> None:
        cutoff = monotonic() - ML_CACHE_TTL_SECONDS
        if self.active_consensus is not None and self.active_consensus.created <= cutoff:
            self.active_consensus = None
        for key in [key for key, record in self.cache.items() if record[0] <= cutoff]:
            self._discard(key)

    def fit(self, key, estimate, spinner, *, size_hint=None):
        # Scipy/scikit-learn consume the arrays without writing into them. Pandas
        # results receive a separate lightweight wrapper on every handoff.
        self.prune_expired()
        record = self.cache.get(key)
        if record is None:
            with st.spinner(spinner):
                result = estimate()
            if result is None:
                return None
            if size_hint is not None and size_hint(result) > self.max_bytes:
                return result
            data, packed = result, False
            if isinstance(result, np.ndarray):
                size = result.nbytes
                if size <= self.max_bytes:
                    data = result.copy()
                    data.setflags(write=False)
                    data = data.view()
            elif isinstance(result, pd.DataFrame):
                size = int(result.memory_usage().sum())
                if size <= self.max_bytes:
                    data = immutable_frame(result)
            else:
                data, packed = dumps(result, protocol=5), True
                size = len(data)
            if size > self.max_bytes:
                return result
            while self.cache and (self.size + size > self.max_bytes or len(self.cache) >= self.max_entries):
                self._discard(next(iter(self.cache)))
            record = monotonic(), size, data, packed, object()
            self.cache[key] = record
            self.size += size
        return self._read(key, record)

    def get(self, key):
        """Read a still-valid result without starting a fit in a hidden view."""
        self.prune_expired()
        record = self.cache.get(key)
        return None if record is None else self._read(key, record)

    def generation(self, key):
        """Check the identity of a valid result without unpacking it or refreshing its age."""
        self.prune_expired()
        record = self.cache.get(key)
        return None if record is None else record[4]

    def _read(self, key, record):
        self.cache.move_to_end(key)
        _, _, data, packed, generation = record
        result = data
        if packed:
            result = loads(data)
        elif isinstance(data, pd.DataFrame):
            result = data.copy(deep=False)
        if isinstance(result, (np.ndarray, pd.DataFrame)):
            layout = _layout(result) if isinstance(result, pd.DataFrame) else None
            if not isinstance(result, pd.DataFrame) or layout is not None:
                self.results[id(result)] = (ref(result), generation, layout)
        return result


def _session_cache() -> NumericalCache | None:
    if get_script_run_ctx(suppress_warning=True) is None:
        return None
    if "_numerical_clustering_cache" not in st.session_state:
        st.session_state["_numerical_clustering_cache"] = NumericalCache()
    return st.session_state["_numerical_clustering_cache"]


def register_prepared_inputs(*frames: pd.DataFrame) -> None:
    cache = _session_cache()
    if cache is not None:
        cache.register_inputs(*frames)


def cache_estimator(estimator, spinner, *, size_hint=None):
    parameters = signature(estimator)

    @wraps(estimator)
    def cached(*args, **kwargs):
        cache = _session_cache()
        if cache is None:
            return estimator(*args, **kwargs)
        bound = parameters.bind(*args, **kwargs)
        bound.apply_defaults()
        values = tuple(bound.arguments.values())
        key = estimator.__module__, estimator.__name__, cache.matrix_key(values[0]), values[1:]
        return cache.fit(key, lambda: estimator(*args, **kwargs), spinner, size_hint=size_hint)

    return cached
