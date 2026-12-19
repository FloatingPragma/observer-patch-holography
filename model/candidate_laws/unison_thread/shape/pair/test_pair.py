"""Replay of all exports and direct checks on delivered real quadratures."""

import json

import numpy as np
import pytest

from . import read


def same(a, b):
    if isinstance(a, dict):
        assert a.keys() == b.keys()
        for k in a:
            same(a[k], b[k])
    elif isinstance(a, list):
        for x, y in zip(a, b, strict=True):
            same(x, y)
    elif isinstance(a, float):
        assert a == pytest.approx(b, rel=1e-7, abs=1e-10)
    else:
        assert a == b


def test_replay():
    r = read.report()
    same(r, json.loads((read.export.HERE / "results.json").read_bytes()))
    assert r["runs"] == 1216 and r["groups"] == 304
    assert r["third_both"] == 18 and r["third_overlap"] == 0
    assert r["third_peak_individual"] > 0.1
    assert [len(a["agreed_through"]) for a in r["appointment"]] == [7, 6, 4, 2, 2]
    assert sum(k == 5 for k in r["first_response"].values()) == 20
    assert min(r["first_response"].values()) == 5
    assert all(
        w["surface_error"] < 1e-10 for z in r["sections"].values() for w in z["writes"]
    )


def test_independent_witness():
    keys, x, *_ = read.load()
    raw = x["rate"].reshape(-1, 4, 6, 42, 4)
    proof = json.loads((read.export.HERE / "results.json").read_bytes())["witness"]
    for j, block in enumerate(("triplet", "doublet")):
        a = proof[block]
        values = raw[
            [keys.index(f"all:1591006:-1:{b}") for b in a["bits"]],
            :,
            4,
            16,
            2 * j : 2 * j + 2,
        ]
        contrast = np.array([-0.5, 0.5, 0.5, -0.5])
        D = contrast @ values
        w = np.array(a["weights"])
        np.testing.assert_allclose(w @ D, 0, atol=1e-14)
        assert sum(abs(w)) == pytest.approx(1)
        # Translating the meter removes the same arbitrary unknown offset.
        for center in [0, values[0, 0]]:
            score = w @ (((values - center) ** 2).sum(-1) @ contrast)
            assert score == pytest.approx(a["observed"], abs=1e-13)
            assert abs(score) > 8e-6


def test_appointment_control():
    keys, x, *_ = read.load()
    g = read.gains(x["words"], x["lab"], read.forecast.PAIRS, x["n"]).reshape(
        -1, 4, 6, 120
    )
    window = x["n"].reshape(-1, 4).min(1)
    # A deliberate mislabelling in this unit test must break the pp prediction.
    x["lab"][2, 1, 0] = x["lab"][2, 1, 0, ::-1].copy()
    with pytest.raises(AssertionError):
        read.order.compare(keys, x, g, window)
