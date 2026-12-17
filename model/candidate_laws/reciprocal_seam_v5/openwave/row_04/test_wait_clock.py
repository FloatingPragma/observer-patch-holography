"""Independent full-generator controls and interval inversion of the two-detector guide."""

import json
from math import acos, asin, atan, pi, sin, sqrt, tan

import numpy as np
import pytest
from flint import arb, ctx
from scipy.linalg import expm
from scipy.optimize import brentq

from . import wait_clock as wc


def invert_interval(inputs, epsilon):
    x, y, z = [arb(v, epsilon) for v in inputs]
    p = 1 - x.sqrt()
    a = (3 * z / (2 * p * (1 - p))).sqrt().asin()
    b = ((((1 - p**2) ** 2 - y) / (8 * p * (1 - p))).sqrt() / (1 - p)).acos()
    d = b - 2 * a
    assert d > 0 and d < arb(".1")

    def lower_or_upper(low):
        target, delta = (p.lower(), d.lower()) if low else (p.upper(), d.upper())

        def residual(t):
            return (1 - (delta / t) ** 2) * t.sin() ** 2 - target

        l, h = arb(".6").lower(), arb(1)
        assert residual(l) < 0 < residual(h)
        for _ in range(75):
            mid = (l + h) / 2
            value = residual(mid)
            if value < 0:
                l = mid
            else:
                assert value > 0
                h = mid
        return l if low else h

    w = lower_or_upper(True).union(lower_or_upper(False))
    g = (w**2 - d**2).sqrt()
    phi = (d * w.tan() / w).atan()
    scale = 1 + (a - phi) / d
    return g, 2 * d / 9, scale


def test_inverse_and_prediction():
    data = json.loads(wc.OUT.read_text())
    new = wc.replay()
    for name in (
        "manifest",
        "receivers",
        "columns",
        "calibration_field",
        "inputs",
        "held_field",
        "held",
    ):
        assert data[name] == new[name]
    for key in ("estimate", "controls"):
        for name, value in data[key].items():
            np.testing.assert_allclose(new[key][name], value, atol=1e-12, rtol=0)
    np.testing.assert_allclose(
        new["held_prediction"], data["held_prediction"], rtol=0, atol=1e-12
    )
    np.testing.assert_allclose(new["held_prediction"], data["held"], rtol=0, atol=1e-12)
    with ctx.workprec(192):
        g, chi, scale = invert_interval(data["inputs"], 1e-7)
        assert abs(g - arb.pi() / 4) < arb(".0000021")
        assert abs(chi - arb(1) / 108) < arb(".0000036")
        assert abs(scale - 1) < arb(".00063")
        assert abs(invert_interval(data["inputs"], 1e-5)[2] - 1) < arb(".066")
    # Price per occupied link, including the perturbed idle scaling.
    per = 3.6e-6 + 0.00063 * (1 / 108 + 3.6e-6)
    assert 4 * 3 * (2 * 2.1e-6 + 16 * per) < 0.0019
    records = json.loads(wc.tree_return.FILE.read_text())
    errors = []
    for trial, old, record in zip(
        new["trees"], data["trees"], records["entries"], strict=True
    ):
        assert trial["home"] == old["home"] == record["home"]
        for key in ("positive", "negative"):
            assert abs(trial[key] - old[key]) < 1e-12
        for n in record["counts"]:
            errors.append(
                [
                    abs(trial[key] - n / records["trials"])
                    for key in ("positive", "negative")
                ]
            )
    assert np.max(np.array(errors)[:, 0]) < 0.001765
    assert (np.array(errors) > 0.0065).sum(axis=0).tolist() == [0, 15]


def native(field, scale):
    """Change the idle electric term in each generator before exponentiation."""
    wave = wc.wave
    guide = wave.Guide(wave.registration(), field)
    values = np.array([field if j % 2 == 0 else -3 - field for j in range(11)])
    values[0] = 3 + 4 * field
    flux = values + 3 * (np.arange(12)[:, None] > np.arange(11))
    layers = []
    for contacts in guide.calendar:
        h = np.diag(
            (flux**2) @ np.where(np.isin(np.arange(11), contacts), 1.0, scale) / 108
        )
        for i in contacts:
            h[i : i + 2, i : i + 2] += pi / 4 * np.array([[1, -1], [-1, 1]])
        layers.append(expm(-1j * h))
    a, b, c = layers
    u = a @ c @ b
    observed = wc.gap_floor.observe(u)
    result = (observed["sharp4"], abs((u @ u)[6, 6]) ** 2, observed["odd4"])
    if scale == 1:
        np.testing.assert_allclose(result[:2], guide.sharp(), atol=1e-13, rtol=0)
    return result


@pytest.mark.parametrize("field", [-1, 0])
def test_native_two_orders(field):
    for scale in (0, 0.25, 0.5, 1, 1.4, 2):
        d = (6 * field + 9) / 216
        reading = native(field, scale)
        np.testing.assert_allclose(
            reading, wc.rates(pi / 4, d, scale), rtol=0, atol=1e-13
        )
        np.testing.assert_allclose(
            wc.decode(*reading), (pi / 4, d, scale), rtol=0, atol=2e-10
        )


def test_transfer_to_the_tenth_home():
    """One shared clock calibration and one independent local ratio test."""
    data = json.loads((wc.OUT.parents[1] / "row_13" / "outward.json").read_text())
    assert data["manifest"] == wc.wave.stream.PIN
    assert data["homes"][-1] == 1557806862
    assert data["columns"] == ["inside", "tagged_inside", "outside", "tagged_outside"]
    assert data["unit"] == 10**9
    with ctx.workprec(192):
        g, chi, _ = invert_interval(next(wc.read())[1], 1e-5)
        for arm, change, cap, local, transferred in (
            ("N", 1, ".50072", ".360", ".479"),
            ("P", -8, ".50111", ".663", ".737"),
        ):
            r = data[arm]
            assert r["delta"] == change
            w = (g**2 + (chi * change / 2) ** 2).sqrt()
            h = (g * w.sin() / w) ** 2
            assert abs(h - arb(1) / 2) + arb(1) / 2 < arb(cap)
            i, j, k, l = [
                arb(r[t][a]) / data["unit"] for t in ("3", "7") for a in (1, 3)
            ]
            assert i > j
            eps = arb(".00100001")
            # Optimize each ratio at opposite error endpoints; denominators stay fixed.
            high = (i + eps) / (i + j)
            low = (l - eps) / (k + l)
            assert 2 * (low - high) > arb(local)
            assert 2 * (low - arb(cap)) > arb(transferred)
            copied_i, copied_o = [arb(r["copied_7"][a]) / data["unit"] for a in (1, 3)]
            assert copied_o / (copied_i + copied_o) < high
            assert abs(j / (i + j) - arb(r["hop"]) / data["unit"]) < arb(".0000001")
            assert abs(arb(r["3"][3]) - arb(r["hop"]) * r["2"][1] / data["unit"]) < 2


def test_long_branch_needs_a_separate_reading():
    (_, inputs), (_, held) = wc.read()
    x, y, z = inputs
    p = 1 - sqrt(x)
    beta = acos(sqrt(((1 - p * p) ** 2 - y) / (8 * p * (1 - p))) / (1 - p))
    alpha = -asin(sqrt(1.5 * z / (p * (1 - p))))
    d = beta - 2 * alpha
    w = brentq(lambda t: (1 - (d / t) ** 2) * sin(t) ** 2 - p, 1.5 * pi, 2 * pi)
    g = sqrt(w * w - d * d)
    scale = 1 + (alpha - atan(d * tan(w) / w)) / d
    assert 0.97 < scale < 0.98 and g > 5
    np.testing.assert_allclose(wc.rates(g, d, scale), inputs, atol=1e-12, rtol=0)
    assert abs(wc.rates(g, d / 3, scale)[0] - held[0]) > 0.0058
