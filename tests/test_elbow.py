"""Common rank geometry, tail guards and session reuse, independent of plot backends."""

from unittest.mock import Mock

import numpy as np
import pytest
from streamlit.testing.v1 import AppTest

from survsig_remastered import elbow


def _profile(left=15, right=20, n=100):
    return np.r_[np.arange(-left, 0) * 10., np.linspace(0, 1, n-left-right), 1. + 10*np.arange(1, right+1)]


def test_finder_rank_uses_original_positions_and_does_not_split_a_plateau():
    steep = np.arange(10, 0, -1) * 10.
    tail = np.linspace(1., 0., 40)
    scores = np.r_[steep, tail]
    assert elbow.finder_k(scores) == 11
    assert elbow.finder_k(scores * 5 + 2) == 11
    assert elbow.finder_k(np.r_[np.inf, scores, -np.inf, np.nan]) == 12
    assert elbow.finder_k(np.r_[steep, np.zeros(40)]) == 10


@pytest.mark.parametrize("curve", [
    [], [1], [1, 2, 4], np.zeros(100), np.arange(100),
    np.linspace(0., 1., 100)**1.02, [np.inf, np.nan, -np.inf],
])
def test_unresolved_curves_never_invent_a_breakpoint(curve):
    assert elbow.finder_k(curve[::-1]) is None
    with pytest.raises(ValueError, match="No clear elbow detected"):
        elbow.distribution_cutoffs(curve)


def test_tails_come_from_original_values_with_or_without_ties_or_missing_values():
    curve = _profile()
    curve[15:20] = 0.
    # Keep the largest jump at the boundary, with a tie on either side.
    curve[80:] = np.r_[np.repeat(11., 3), np.arange(12, 29)]
    shuffled = np.random.default_rng(42).permutation(np.r_[curve, np.nan, np.inf, -np.inf])
    assert elbow.distribution_cutoffs(shuffled) == (0., 11.)
    assert elbow.distribution_cutoffs(shuffled, elbow.LOWER) == (0.,)
    assert elbow.distribution_cutoffs(shuffled, elbow.UPPER) == (11.,)
    assert elbow.distribution_cutoffs(curve * 3 - 10) == (-10., 23.)
    np.testing.assert_array_equal(np.bincount(np.searchsorted([0., 11.], curve, side="right")), [15, 65, 20])


@pytest.mark.parametrize("n, minimum", [(30, 5), (100, 10), (101, 11), (10205, 1021)])
def test_disallowed_tail_is_not_clipped_to_the_group_limit(n, minimum):
    assert elbow.distribution_cutoffs(_profile(minimum, minimum, n)) == (0., 11.)
    small = _profile(minimum - 1, minimum, n)
    with pytest.raises(ValueError, match="Try Upper elbow"):
        elbow.distribution_cutoffs(small)
    with pytest.raises(ValueError, match="No clear elbow"):
        elbow.distribution_cutoffs(small, elbow.LOWER)
    assert elbow.distribution_cutoffs(small, elbow.UPPER) == (11.,)


def test_undersized_middle_rejects_both_but_keeps_each_valid_side():
    curve = _profile(457, 457, 1000)
    with pytest.raises(ValueError, match="Lower elbow or Upper elbow"):
        elbow.distribution_cutoffs(curve)
    assert elbow.distribution_cutoffs(curve, elbow.UPPER) == (11.,)
    assert elbow.distribution_cutoffs(curve, elbow.LOWER) == (0.,)


def test_preview_reuses_the_same_session_result_across_modes_but_checks_all_values(monkeypatch):
    worker = Mock(wraps=elbow._bend)
    monkeypatch.setattr(elbow, "_bend", worker)
    app = AppTest.from_string("""
import streamlit as st
from survsig_remastered.elbow import BOTH, LOWER, UPPER, distribution_cutoffs
mode = st.selectbox("Mode", [BOTH, LOWER, UPPER])
st.write(distribution_cutoffs(st.session_state.values_to_cut, mode))
""")
    profile = _profile(2200, 2100, 10205)
    app.session_state.values_to_cut = profile
    app.run()
    assert not app.exception and worker.call_count == 2
    app.selectbox[0].select(elbow.UPPER).run()
    assert not app.exception and worker.call_count == 2
    edited = profile.copy()
    edited[2000] += .2
    app.session_state.values_to_cut = edited
    app.run()
    assert not app.exception and worker.call_count == 4
