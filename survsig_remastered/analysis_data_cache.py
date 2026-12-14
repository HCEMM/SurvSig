"""Bounded, session-scoped caches for derived analysis data."""

from functools import wraps

import streamlit as st
from streamlit.runtime.scriptrunner import get_script_run_ctx

from .cache_policy import ML_CACHE_TTL_SECONDS


def cache_analysis_data(*, max_entries: int, show_spinner: bool | str = False):
    def decorate(function):
        cached = st.cache_data(
            max_entries=max_entries, show_spinner=show_spinner,
            ttl=ML_CACHE_TTL_SECONDS, scope="session",
        )(function)

        @wraps(function)
        def call(*args, **kwargs):
            if get_script_run_ctx(suppress_warning=True) is None:
                return function(*args, **kwargs)
            return cached(*args, **kwargs)

        return call

    return decorate
