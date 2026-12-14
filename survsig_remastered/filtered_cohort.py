"""One ordered, private expression slice per active or reference cohort."""
from tempfile import TemporaryFile
from time import monotonic

import numpy as np
import pandas as pd
import streamlit as st

from .cache_policy import ML_CACHE_TTL_SECONDS
from .cohort import CohortData, subtype_samples

_MMAP_MIN = 32 * 1024**2
_BLOCK = 8 * 1024**2


def _slice(expression, positions):
    """Match pandas column ordering. Stream large, noncontiguous slices to an anonymous file."""
    types = expression.dtypes.unique()
    if (len(types) != 1 or not isinstance(types[0], np.dtype) or types[0].kind != "f"
            or len(expression) * len(positions) * types[0].itemsize < _MMAP_MIN):
        return expression.iloc[:, positions]
    shape = len(expression), len(positions)
    order = "F" if expression.iloc[:2, positions].to_numpy(copy=False).flags.f_contiguous else "C"
    source = expression.to_numpy(copy=False)
    try:
        # Keep at most one block resident while writing and never publish a path.
        with TemporaryFile() as output:
            batch = max(1, _BLOCK // (types[0].itemsize * shape[0 if order == "F" else 1]))
            if order == "F":
                for start in range(0, shape[1], batch):
                    output.write(source[:, positions[start:start+batch]].tobytes(order="F"))
            else:
                for start in range(0, shape[0], batch):
                    output.write(source[start:start+batch, positions].tobytes(order="C"))
            output.flush()
            values = np.memmap(output, mode="r", dtype=types[0], shape=shape, order=order)
        return pd.DataFrame(values, index=expression.index, columns=expression.columns.take(positions), copy=False)
    except OSError:
        return expression.iloc[:, positions]


def tcga_subset(root, data, tumors, samples, *, preview):
    from .cohort_cache import selected_tcga_expression

    key = "_filtered_active"
    identity = ("tcga-shards", data.cache_token, tumors, tuple(samples))
    saved = None if preview else st.session_state.get(key)
    if saved is not None and saved[0] == identity and monotonic() - saved[1] < ML_CACHE_TTL_SECONDS:
        matrix = saved[2]
    else:
        if not preview:
            st.session_state.pop(key, None)
        del saved
        matrix = selected_tcga_expression(root, data, samples)
        if not preview:
            st.session_state[key] = identity, monotonic(), matrix
    return CohortData(data.cohort, matrix, data.annotations.loc[samples],
                      data.survival.loc[samples[samples.isin(data.survival.index)]], data.endpoint,
                      data.subtype_fields, data.cache_token)


def filtered_cohort(data: CohortData, selected, mode: str, *, reference=False, samples=None):
    key = "_filtered_reference" if reference else "_filtered_active"
    if samples is None:
        samples = subtype_samples(data, selected, mode=mode)
    source = data.expression
    if not data.cache_token or not len(samples) or samples.equals(source.columns):
        st.session_state.pop(key, None)
        return data.for_samples(samples)
    positions = source.columns.get_indexer(samples)
    if np.all(np.diff(positions) == 1):
        st.session_state.pop(key, None)
        return data.for_samples(samples)
    identity = (data.cohort, data.cache_token, tuple(samples))
    saved = st.session_state.get(key)
    if (saved is None or saved[0] != identity or monotonic() - saved[1] >= ML_CACHE_TTL_SECONDS
            or not source.index.equals(saved[2].index)):
        st.session_state.pop(key, None)
        del saved
        saved = identity, monotonic(), _slice(source, positions)
        st.session_state[key] = saved
    # Survival fields can change without any change to the expression matrix.
    return CohortData(data.cohort, saved[2], data.annotations.loc[samples],
                      data.survival.loc[samples[samples.isin(data.survival.index)]], data.endpoint,
                      data.subtype_fields, data.cache_token)
