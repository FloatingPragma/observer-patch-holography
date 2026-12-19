"""Independent clock, projection and measurement checks on a complete delivery."""

import json

import numpy as np

from ...chime import ports
from ...unison_loom import reader
from .. import clock, clock_trial
from ..reunion_clock import compare
from ..reunion_stock import read
from . import hands


def booking():
    key = "L2-826093"
    root = read.records.generate.HERE
    row = json.loads((root / "spindle.json").read_bytes())[key]
    return "sample", key, root / "sample" / "spindle", row


def test_routes():
    _, info, tape, signs = compare.delivered(booking())
    delta = tape["lo"] - tape["hi"]
    mask, data, pred = hands.design(info, delta[: hands.WIDTH])
    np.testing.assert_array_equal(mask, signs[: hands.WIDTH] != 0)
    # The general hand polynomial propagates every age, rebuilding the
    # links with a series exponential instead of the native spectral step.
    trigger = signs[: clock.STOP] != 0
    d = clock.design(info, delta[: clock.STOP], trigger.astype(int))
    mesh = reader.layout(info)
    home, tags = clock_trial.routes(info, mesh, d, trigger)
    use = (d["age"] == 1) & (d["write"] >= 2) & (d["write"] <= hands.WIDTH)
    np.testing.assert_array_equal(home[use], data["src"])
    np.testing.assert_array_equal(tags[use, -1] > 0, data["crossed"])
    np.testing.assert_array_equal(d["write"][use], data["t"] + 1)
    np.testing.assert_array_equal(d["receiver"][use], data["dest"])
    amp = np.column_stack((d["poly"][use, :2], d["high"][use]))
    np.testing.assert_allclose(amp, data["amp"], atol=1e-8, rtol=0)
    assert np.any(data["selected"])
    assert not np.any(data["selected"] & ~data["destination"])
    assert np.all(data["t"][data["selected"]] >= 2)
    # Read every spatial mean via the opposite endpoints, prefix and
    # suffix products and the independent Taylor step.
    words = read.words(info, mesh)
    w = reader.pulses(ports.H[mesh.port], delta[0] / np.sqrt(12))
    field = np.zeros_like(w)
    other = []
    for row in words[: hands.WIDTH]:
        channels, grad = reader.loops_and_gradient(mesh, w)
        other.append(np.mean(0.4 * channels[:, 0] / 3 + 0.6 * channels[:, 2] / 2))
        field += (row[:, 1] - row[:, 3])[:, None, None] * reader.Y - grad / 3
        w = w @ reader.drift(field)
    np.testing.assert_allclose(other[1:], pred, atol=1e-8, rtol=0)


def test_envelope():
    _, _, _, data = hands.observe(booking())
    amp = data["amp"]
    a, b = 0.55 * data["low"], 2.5 * data["high"]
    lo, hi = hands.envelope(amp, a, b)
    for t in np.linspace(0, 1, 313):
        p = hands.chance(amp, (1 - t) * a + t * b)
        assert np.all((lo <= p) & (p <= hi))
    p = np.array([0.15, 0.65, 0.80])
    lo, hi = np.array([0.2, 0.4, 0.1]), np.array([0.5, 0.7, 0.2])
    plus, minus = [
        hands.evidence(p, lo, hi, np.full(3, bit))[:, 1] for bit in (True, False)
    ]
    for r in [lo, hi]:
        assert np.all(r * np.exp(plus) + (1 - r) * np.exp(minus) <= 1 + 1e-14)
    assert plus[1] == minus[1] == 0


def test_replay():
    saved = json.loads((hands.HERE / "hands.json").read_bytes())
    key, _, summary, entries = hands.observe(booking())
    ref = saved["cases"][key]
    for name in ("se", "means", "calibrated"):
        np.testing.assert_allclose(summary[name], ref[name], atol=1e-8, rtol=0)
    for panel, stats in hands.direct(entries).items():
        for name, values in stats.items():
            np.testing.assert_allclose(values, ref["panels"][panel][name], atol=1e-5)
    assert set(saved["cases"]) == set(
        json.loads((read.HERE / "read.json").read_bytes())["cases"]
    )
    for level, result in saved["levels"].items():
        rows = [v for k, v in saved["cases"].items() if k.startswith(level)]
        for record in rows:
            gap = np.array(record["means"]) - np.array(record["calibrated"])
            assert abs(gap).max() < saved["z"] * record["se"]
            assert not record["nonpositive"]
        for panel, expected in result["panels"].items():
            for stat, values in expected.items():
                total = np.sum([r["panels"][panel][stat] for r in rows], axis=0)
                np.testing.assert_allclose(values, total, atol=1e-6)
