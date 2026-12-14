"""Check the regional readouts independently of the replayed receipt."""

import json
import numpy as np
from . import regional as r


def test_register():
    data = json.loads(r.OUT.read_bytes())
    assert r.read() == data
    assert data["proper_volume"] is data["stress_normalization"] is None
    settings = np.array(data["settings"])
    assert np.all(np.diff(settings, axis=0) >= 0)
    for radius, k in enumerate(r.TICKETS, 1):
        assert np.array_equal(
            k * radius, 6 * np.maximum(radius**2 - np.arange(-2, 3) ** 2, 0)
        )
    rows = data["cases"]
    hist0 = np.array(rows["reference"]["channels"]) / data["scale"]
    for arm in rows.values():
        hist = np.array(arm["channels"]) / data["scale"]
        assert hist.min() >= 0
        assert abs(hist.sum(axis=1) - 1).max() < 1e-9

        def h(a):
            return settings @ r.entropy(a) / data["budget"]

        e = 1e-5
        diff = (h(hist0 + e * (hist - hist0)) - h(hist0 - e * (hist - hist0))) / (2 * e)
        assert abs(diff - np.array(arm["from_replies"]) / data["scale"]).max() < 1e-8
        assert max(arm["residual"]) <= 10
    assert rows["minus"]["slope"][:2] == rows["plus"]["slope"][:2]
    assert rows["minus"]["slope"][2] > 0 > rows["plus"]["slope"][2]


def test_signed_pool_and_precision():
    signed = r.TICKETS @ r.f.EARLY.T
    assert np.array_equal(signed.sum(axis=1), r.COUNT)
    assert np.all(signed[:, 1] + signed[:, 2] < 0)
    assert np.abs(signed).sum(axis=1).tolist() == [42, 174, 286]
    data = json.loads(r.OUT.read_bytes())
    want = np.array(data["cases"]["matched"]["slope"]) / data["scale"]
    error = 16 * 0.551 * 1.0001e-5 * np.abs(signed).sum(axis=1) / r.BUDGET
    assert (want > error).all() and error.max() < 0.000133
    assert want[1] - want[2] > error[1] + error[2]
    # A stationary input gives a reflected row at alternate ages.
    a, b = 72 - 5, 72 + 10  # 360 times the exact stationary marker probabilities
    rates = np.array([a, a, b, b, a, a, a, a, b])
    assert signed[0] @ rates < a * r.COUNT[0]


def test_reference_scaling():
    assert r.COUNT.tolist() == [18, 90, 190]
    w = np.array([5, -8, 3])
    assert w.sum() == w @ [1, 4, 9] == 0 and w @ r.COUNT == -60


def test_area_prediction():
    # Exact slope coefficients in the independent stationary variations dx,dy.
    response = np.array([[2, 0], [2, 1], [1, 2], [2, 1], [2, 0]])
    k = r.TICKETS @ response
    assert (k @ [1, 1]).tolist() == [18, 90, 190]
    assert (k @ [-4, 9]).tolist() == [84, 186, 124]
    assert ([155, -88, 27] @ k).tolist() == [0, 0]
    assert 190 * 42 * 55**2 > 18 * 62 * 145**2
    # Directly measured derivatives can include rounding of half a unit per row.
    data = json.loads(r.OUT.read_bytes())
    for name in ("uniform", "second_harmonic", "one_percent", "matched"):
        slope = np.array(data["cases"][name]["slope"])
        assert abs([155, -88, 27] @ slope) <= 135
    for name, ratio in [("matched", [42, 93, 62]), ("uniform", [18, 90, 190])]:
        slope = np.array(data["cases"][name]["slope"])
        assert np.max(abs(np.outer(ratio, slope) - np.outer(slope, ratio))) <= max(
            ratio
        )
    # A nonstationary coherence supplies a discriminating control.
    assert (
        abs([155, -88, 27] @ np.array(data["cases"]["minus"]["slope"])) > data["scale"]
    )
