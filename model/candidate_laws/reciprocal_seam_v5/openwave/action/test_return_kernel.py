"""Check the detector inverse against both schedules and independent local blocks."""

import json
from math import cos, hypot, pi, sin

import numpy as np
import pytest
from flint import arb, ctx

from . import return_kernel as k


def independent(steps, weights):
    """Single-deficit path. Subtract the common all-links launch price."""
    price = np.cumsum([0, *weights]) / 108
    unit = np.eye(4, dtype=complex)
    g = pi / 4
    for layer in steps:
        gate = np.diag(np.exp(-1j * price))
        for i in layer:
            d = (price[i + 1] - price[i]) / 2
            w = hypot(g, d)
            block = np.array([[-d, -g], [-g, d]])
            gate[i : i + 2, i : i + 2] = np.exp(-1j * (price[i] + d + g)) * (
                cos(w) * np.eye(2) - 1j * sin(w) / w * block
            )
        unit = gate @ unit
    return unit


def test_paths_and_forecasts():
    out = k.report()
    old = json.loads(k.OUT.read_text())
    assert out["manifest"] == old["manifest"]
    assert json.loads(json.dumps(k.QUESTIONS)) == old["questions"]
    for row, saved in zip(out["panels"], old["panels"], strict=True):
        assert row.keys() == saved.keys()
        for key, value in row.items():
            if isinstance(value, str):
                assert value == saved[key]
            else:
                assert value == pytest.approx(saved[key], rel=0, abs=2e-11)
        assert row["visits"] == [1, 2, 3]
        assert min(map(abs, row["home_changes"])) > 0.053
        layers = ((0,), (1,), (2,)) if row["route"] == "via_A1" else ((1,), (0, 2))
        unit = independent(layers, [16 + 8 * e for e in row["fields"]])
        assert [k.rate(unit, *q) for q in k.QUESTIONS] == pytest.approx(
            row["home_inputs"], abs=2e-13
        )
        for forecast, record in (
            ("local_hops", "price_prediction"),
            ("arrival_prediction", "first_arrivals"),
            ("joint_prediction", "joint_hits"),
            ("home_prediction_4_8", "unmarked_4_8"),
        ):
            assert row[forecast] == pytest.approx(row[record], rel=0, abs=2e-11)
    for i in (0, 3):
        base, rev, changed = out["panels"][i : i + 3]
        assert abs(base["unmarked_4_8"][0] - rev["unmarked_4_8"][0]) > 0.31
        assert base["local_hops"] == pytest.approx(rev["local_hops"], abs=2e-13)
        assert base["local_hops"][2] - changed["local_hops"][2] > 0.043
        # One scalar amplitude with no memory would predict x squared at visit 2.
        x, y = base["home_inputs"][:2]
        assert y - x * x > 0.28


def test_independent_errors():
    with ctx.workprec(128):
        # Five-home sharp and strict calibrations have independent 1e-7 errors.
        cal = json.loads(k.strict_price.OUT.read_bytes())["calibration"]
        p, a = [arb(cal[key], 1e-7) for key in ("sharp", "strict")]
        r = (a - arb(1) / 2) / p
        scale = (1 + r * r).sqrt()
        g = (p.sqrt() * scale).asin() / scale
        for row in json.loads(k.OUT.read_bytes())["panels"]:
            inputs = row["home_inputs"]
            for hop, nominal, field in zip(
                k.peel(inputs, 1e-5), row["local_hops"], row["fields"], strict=True
            ):
                assert abs(hop - nominal) < 0.0036

                def at(chi, field=field):
                    w = (g * g + (chi * (8 + 4 * field)) ** 2).sqrt()
                    assert 0 < w < arb.pi() / 2
                    return (g * w.sin() / w) ** 2

                assert at(arb("0.0080")) > hop > at(arb("0.0105"))
            late = row["unmarked_4_8"]
            assert abs(k.decode(inputs, 1e-6)[0] - late[0]) < 0.004
            assert abs(k.decode(inputs, 1e-8)[1] - late[1]) < 0.022


def test_real_gates_without_a_phase_standard():
    # Deliberate real-phase degeneracy: the determinant still reads the hops.
    unit = np.eye(4)
    target = [0.25, 0.5, 0.75]
    for i, p in enumerate(target):
        c, s = (1 - p) ** 0.5, p**0.5
        unit[i : i + 2] = np.array([[c, -s], [s, c]]) @ unit[i : i + 2]
    readings = [k.rate(unit, *args) for args in k.QUESTIONS]
    with ctx.workprec(128):
        assert [float(h) for h in k.peel(readings)] == pytest.approx(target, abs=1e-12)
        with pytest.raises(ValueError, match="second return phase"):
            k.decode(readings, 1e-8)
