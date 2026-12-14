import numpy as np
import pandas as pd
import pytest

from survsig_remastered import numerical_cache


def test_prepared_matrix_and_transpose_use_stable_keys_without_hashing(monkeypatch):
    cache = numerical_cache.NumericalCache()
    frame = pd.DataFrame(np.arange(12.0).reshape(3, 4), index=list("abc"), columns=list("wxyz"))
    prepared = numerical_cache.immutable_frame(frame)
    cache.register_inputs(prepared)

    def unexpected_hash(_matrix):
        raise AssertionError("Prepared matrices should use a revision key.")

    monkeypatch.setattr(numerical_cache, "_content_key", unexpected_hash)
    key = cache.matrix_key(prepared.T)
    cache.register_inputs(prepared)
    assert key == cache.matrix_key(prepared.T)
    assert key != cache.matrix_key(prepared)
    newer = numerical_cache.immutable_frame(frame + 1)
    cache.register_inputs(newer)
    assert key != cache.matrix_key(newer.T)


def test_owned_input_storage_is_reused_and_cache_does_not_retain_it():
    cache = numerical_cache.NumericalCache()
    frame = pd.DataFrame(np.arange(12.0).reshape(3, 4))
    frozen = numerical_cache.immutable_frame(frame, copy_values=False)
    assert np.shares_memory(frame.to_numpy(), frozen.to_numpy())
    assert not frozen.to_numpy().flags.writeable
    with pytest.raises(ValueError):
        frozen.to_numpy()[0, 0] = 50
    assert not np.shares_memory(frame.to_numpy(), numerical_cache.immutable_frame(frame).to_numpy())
    cache.register_inputs(frozen)
    weak_reference = cache.inputs[0]
    del frozen
    assert weak_reference() is None


def test_untracked_values_and_labels_are_part_of_the_key():
    cache = numerical_cache.NumericalCache()
    original = pd.DataFrame([[1.0, 2.0]], index=["row"], columns=["left", "right"])
    assert cache.matrix_key(original) == cache.matrix_key(original.copy())
    assert cache.matrix_key(original) != cache.matrix_key(original.rename(columns={"left": "other"}))
    assert cache.matrix_key(original) != cache.matrix_key(original + 1)


def test_cache_reuses_read_only_array_and_bounds_memory(monkeypatch):
    cache = numerical_cache.NumericalCache(max_bytes=32)
    monkeypatch.setattr(numerical_cache, "_session_cache", lambda: cache)
    calls = []

    def estimate(data, scale):
        calls.append(scale)
        return data * scale

    fit = numerical_cache.cache_estimator(estimate, "Fit")
    data = np.arange(4.0)
    first = fit(data, 2)
    assert fit(data, scale=2) is first
    assert not first.flags.writeable
    with pytest.raises(ValueError):
        first.setflags(write=True)
    fit(data, 3)
    fit(data, 2)
    assert calls == [2, 3, 2]


def test_cache_sweeps_all_expired_results_without_reusing_their_generations(monkeypatch):
    cache = numerical_cache.NumericalCache()
    now = 100.0
    monkeypatch.setattr(numerical_cache, "monotonic", lambda: now)
    first = cache.fit("embedding", lambda: np.array([1.0]), "Fit")
    generation = cache.matrix_key(first)
    cache.fit("inactive", lambda: np.array([3.0]), "Fit")
    now += numerical_cache.ML_CACHE_TTL_SECONDS - 1
    assert cache.fit("embedding", lambda: np.array([2.0]), "Fit") is first

    now += 1
    newer = cache.fit("embedding", lambda: np.array([2.0]), "Fit")
    assert cache.matrix_key(newer) is not generation
    assert newer.tolist() == [2.0]
    assert list(cache.cache) == ["embedding"]
    assert cache.size == newer.nbytes


def test_oversized_structured_results_are_skipped_before_serializing():
    cache = numerical_cache.NumericalCache(max_bytes=8)

    def result():
        return None

    assert cache.fit("large", lambda: result, "Fit", size_hint=lambda _: 16) is result
    assert not cache.cache


def test_read_without_fitting_drops_expired_ranking(monkeypatch):
    cache = numerical_cache.NumericalCache()
    monkeypatch.setattr(numerical_cache, "monotonic", lambda: 10)
    assert cache.get("new") is None
    cache.fit("run", lambda: (pd.DataFrame({"n": [5]}), 7), "Scan")
    rows, count = cache.get("run")
    rows.iloc[0, 0] = 8
    assert count == 7 and cache.get("run")[0].iloc[0, 0] == 5
    monkeypatch.setattr(numerical_cache, "monotonic", lambda: 10 + numerical_cache.ML_CACHE_TTL_SECONDS)
    assert cache.get("run") is None


def test_generation_checks_ttl_without_unpacking(monkeypatch):
    cache = numerical_cache.NumericalCache()
    monkeypatch.setattr(numerical_cache, "monotonic", lambda: 10)
    cache.fit("run", lambda: ("value",), "Fit")
    generation = cache.generation("run")
    assert generation is not None
    with monkeypatch.context() as changes:
        changes.setattr(numerical_cache, "loads", lambda _: pytest.fail("unnecessary unpacking"))
        assert cache.generation("run") is generation
        changes.setattr(numerical_cache, "monotonic", lambda: 10 + numerical_cache.ML_CACHE_TTL_SECONDS)
        assert cache.generation("run") is None
    cache.fit("run", lambda: ("value",), "Fit")
    assert cache.generation("run") is not generation


def test_lazy_nmf_registration_keeps_existing_live_input_generation():
    cache = numerical_cache.NumericalCache()
    source = numerical_cache.immutable_frame(pd.DataFrame([[-2., 1.]]))
    shifted = numerical_cache.immutable_frame(source + 2)
    cache.register_inputs(source)
    previous = cache.matrix_key(source.T)
    cache.register_inputs(source, shifted)
    assert cache.matrix_key(source.T) is previous
    assert cache.matrix_key(shifted.T) is not previous
