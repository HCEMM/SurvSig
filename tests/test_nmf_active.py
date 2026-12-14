from io import BytesIO
from types import SimpleNamespace

import numpy as np
import pandas as pd
import pytest
from PIL import Image

from survsig_remastered import legacy_embeddings as embeddings
from survsig_remastered import nmf_preview, numerical_cache


@pytest.mark.parametrize("storage", ["memory", "disk", "unavailable"])
def test_stochastic_consensus_survives_evictions_and_preserves_input_isolation(monkeypatch, storage):
    now = 1.
    cache = numerical_cache.NumericalCache(max_bytes=4096 if storage == "memory" else 16, max_entries=1)
    monkeypatch.setattr(numerical_cache, "_session_cache", lambda: cache)
    monkeypatch.setattr(numerical_cache, "monotonic", lambda: now)
    samples = pd.Index(["S2", "S1", "S3"])
    calls = []

    def fit(data, *args):
        calls.append(args)
        order = data["sim1"].columns[::-1]
        result = SimpleNamespace(consensus_matrix_h={"sim1": np.eye(3)},
                                 consensus_column_ids={"sim1": order})
        return result, {"sim1": pd.DataFrame([[len(calls), 0, 0]], columns=order)}

    def disk_full():
        raise OSError("Temporary space exhausted")

    if storage == "unavailable":
        monkeypatch.setattr(embeddings, "TemporaryFile", disk_full)
    session = "one"
    callback = embeddings._nmf_callback(fit, lambda: session)
    matrix = pd.DataFrame([[0., 4., 1.]], columns=samples)

    def run(frame=matrix, k=2):
        return callback({"sim1": frame}, k, 25, 4, .005)

    first, labels = run()
    labels["sim1"].iloc[0, 0] = 100
    values = first.consensus_matrix_h["sim1"]
    if storage == "unavailable":
        assert values is None
    else:
        assert isinstance(values, np.memmap) == (storage == "disk")
        with pytest.raises(ValueError):
            values[0, 0] = 1
        np.testing.assert_array_equal(values, np.eye(3))
    for i in range(3):
        cache.fit(i, lambda: np.arange(2), "Other projection")
    repeated, labels = run()
    assert labels["sim1"].iat[0, 0] == 1
    assert repeated.generation is first.generation
    assert repeated.consensus_column_ids["sim1"].equals(samples[::-1])
    assert len(calls) == 1
    now += numerical_cache.ML_CACHE_TTL_SECONDS
    assert run()[0].generation is not first.generation
    run(k=3)
    run(frame=matrix + 1, k=3)
    run(frame=matrix + 1, k=3)
    session = "two"
    run(frame=matrix + 1, k=3)
    assert len(calls) == 5


def test_large_consensus_downloads_retain_order_palette_and_cell_resolution():
    names = tuple(f"TCGA-{i:04d}" for i in range(1100, 0, -1))
    matrix = np.eye(len(names))
    matrix[0, 1] = matrix[1, 0] = .5
    settings = matrix, names, ("#0000FF", "#FFFFFF", "#FF0000"), 10
    image = Image.open(BytesIO(nmf_preview.image_bytes(*settings)))
    small = Image.open(BytesIO(nmf_preview.image_bytes(*settings, preview=True)))
    assert small.width < image.width
    # The upper row starts with one exact maximum, midpoint and minimum.
    body = np.asarray(image.convert("RGB"))
    y, x = np.where(np.all(body == (255, 0, 0), axis=-1))
    np.testing.assert_array_equal(body[y[0], x[0]:x[0] + 3], [[255, 0, 0], [255] * 3, [0, 0, 255]])
    assert nmf_preview.image_bytes(*settings, pdf=True).startswith(b"%PDF")
    order = pd.read_csv(BytesIO(nmf_preview._order(names)))
    assert order.Sample.tolist() == list(names)
    assert order.Position.tolist() == list(range(1, len(names) + 1))
