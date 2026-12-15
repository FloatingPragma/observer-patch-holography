"""Compare a bare detector, two release arms and a delayed blank."""

from pathlib import Path
import json

import numpy as np
import sympy as sp

from . import tap_clock as t
from ...runner import check


def record():
    return json.loads(Path(t.__file__).with_suffix(".json").read_bytes())


def test_native_releases():
    d = record()
    check(t.read(), d)
    assert d["receiver"] == 1474 and d["stopping"] == dict(
        contacts=31, at_receiver=6, earliest=13, equivalent=[13, 14, 15, 16]
    )
    assert [r["stop"] for r in d["trials"]] == [418, 588]
    for r in d["trials"]:
        for key, angle in r["angles"].items():
            row = r[key]
            assert min(row["upper"]) > 0 and max(row["upper"]) < 1
            assert abs(sum(row["norms"]) - 8) < 1e-11
            assert abs(t.decode(row)) > (0.07 if r["multiple"] == 1 else 0.028)
            assert abs(angle - np.angle(t.decode(row) / t.decode(r["empty"]))) < 1e-10
    assert abs(d["trials"][0]["angles"]["pair"] - d["predictions"]["pair"]) < 0.0012
    assert abs(d["predictions"]["line"] - d["independent_clock"]) < 1e-12


def test_weighting_and_phase_sign():
    rng = np.random.default_rng(8441)
    # Deliberately overlapping launches. Raw rates alone give a biased cross term.
    src = rng.normal(size=(18, 2)) + 1j * rng.normal(size=(18, 2))
    src /= np.linalg.norm(src, axis=0)
    hit = src[[0, 1, 2, 5, 6]]
    rates = t.rates(src, hit)
    expected = np.vdot(*hit.T)
    assert abs(t.decode(rates) - expected) < 1e-15
    # Randomly choosing just one column uses equal, z-independent norms.
    mixed = float(np.sum(abs(hit) ** 2) / 2)
    assert t.decode(dict(norms=[2] * 4, upper=[mixed] * 4)) == 0
    assert abs(t.decode(dict(norms=rates["norms"], upper=[mixed] * 4))) > 0.001
    assert abs(t.p.PHASES.conj() @ rates["upper"] / 2 - expected) > 0.01
    # Compare all four settings with direct flights on the one-target sector.
    c = record()["trials"][0]
    a, b = t.p.coordinates(2)
    src = t.probe(c["parameters"])[a] * t.p.spin(1, 0.5, t.p.TARGET)[1].sum(1)[b, None]
    src /= np.linalg.norm(src, axis=0)
    for z, h in zip(t.p.PHASES, c["one"]["upper"], strict=True):
        v = t.p.flight(t.p.unit(src[:, 0] + z * src[:, 1]), 2, 81)
        assert abs(np.linalg.norm(v[(a == t.TAP) | (b == t.TAP)]) ** 2 - h) < 1e-11


def test_integer_mode_isolation():
    n = sp.Symbol("n", positive=True)

    def scattering(d):
        return (1 - n * n + 4 * d**2 - 4 * sp.I * n * d) / (
            1 - n * n + 4 * d**2 + 4 * sp.I * n * d
        )

    u = scattering(1) / scattering(sp.Rational(1, 2))
    y = 2 * n * (n**2 + 1) / (n**4 + n**2 + 10)
    assert sp.cancel(u - (1 + sp.I * y) / (1 - sp.I * y)) == 0
    assert (
        sp.cancel((n**4 + n**2 + 10) * (3 - 5 * y) - (n - 3) * (3 * n**3 - n**2 - 10))
        == 0
    )
    assert y.subs(n, 2) == sp.Rational(2, 3)
    centre = t.predict(2)
    assert (
        min(abs(centre - v) for v in (t.predict(3), t.predict(1), 2 * t.predict(1)))
        > 0.095
    )
    assert abs(t.p.study.phases(2, 0.5)[2] - np.exp(-1j * 4 * np.arctan(0.5))) < 1e-14


def test_common_delay_and_precision():
    d = record()
    c = t.chart()
    h = [t.blank_history(c, r) for r in t.SETTINGS]
    # A true common shift with unknown positive gains passes the same comparison.
    controls = [np.abs(np.angle(0.55 * a[t.RADIUS - 7] / a)) for a in h]
    # Waiting writes are distinct records with equal local effects.
    assert list(np.flatnonzero(np.max(controls, axis=0) < 1e-12) - t.RADIUS) == [
        -10,
        -9,
        -8,
        -7,
    ]
    assert min(d["smallest_blank_contrast"]) > 8e-5
    assert d["minimum_max_angle"] > 0.35
    assert d["taps"][1]["closest_phase_error"] > 0.0427
    assert np.arcsin(2e-4 / 0.0289) + np.arcsin(2e-4 / 0.00581) < 0.0414
    assert d["minimum_max_visibility"] > 0.0189 and d["visibility_margin"] > 0.0046
    assert d["trials"][1]["pair"]["ordered_weight"][1] < 0.85
    assert np.arcsin(2e-6 / 8e-5) + np.arcsin(2e-6 / 0.028) < 0.026
    assert 0.65 < d["double_difference"] < 0.66
    assert 4 * np.arcsin(2e-4 / 0.07) + 2 * np.arcsin(2e-4 / 0.028) < 0.026
    for m in [0, 1.7, -17.2, 500.5]:
        a, b = [np.exp(1j * r["gap"] * m) for r in d["trials"]]
        assert abs(b / a**2 - 1) < 1e-11


def test_stored_target_and_visibility():
    # Propagate the receiver row via a full guide of basis launches. Sum over
    # all x<j at the receiver before mixing any target outcomes.
    c = t.chart()
    data = record()
    alt = data["stored_target"]
    body = t.p.spin(2, 0.5, t.p.TARGET)[1].sum(1)
    first = t.p.coordinates(2)[0]
    prefix, _ = t.alignment(c)
    kernel = np.eye(t.p.N, dtype=complex)

    def turn(bonds, sign):
        a = np.array(bonds, dtype=int)
        transfer = (1 + sign * 1j) / 2 * (kernel[a] - kernel[a + 1])
        kernel[a] -= transfer
        kernel[a + 1] += transfer

    for bonds in reversed(prefix):
        turn(bonds, -1)
    rows = []
    for i in range(data["trials"][-1]["stop"] + t.RADIUS):
        turn(c["layers"][i % len(c["layers"])], 1)
        rows.append(kernel[t.TAP].copy())
    errors = []
    for trial, info in zip(data["trials"], alt["taps"], strict=True):
        stop = trial["stop"]
        K = np.array(rows[stop - 1 - t.RADIUS : stop + t.RADIUS])
        launch = t.probe(trial["parameters"]) / np.sqrt(trial["pair"]["ordered_weight"])
        taps = np.cumsum(K[:, :, None] * launch, axis=1)[:, :-1]
        mass = np.bincount(first, weights=abs(body) ** 2, minlength=t.p.N)[1:]
        arm = taps[t.RADIUS]
        yes = [np.dot(abs(arm[:, 0] + z * arm[:, 1]) ** 2, mass) for z in t.p.PHASES]
        np.testing.assert_allclose(
            yes,
            np.multiply(info["blank"]["norms"], info["blank"]["upper"]),
            rtol=0,
            atol=2e-12,
        )
        total = np.sum(abs(taps) ** 2, axis=2) @ mass
        vis = 2 * abs((taps[:, :, 0].conj() * taps[:, :, 1]) @ mass) / total
        d = t.baseline(trial["pair"])
        e = alt["rate_error"]
        diff = abs(info["pair_visibility"] - vis)
        errors.append(diff - 6 * e / (total - 2 * e) - 6 * e / (d - 2 * e))
    assert abs(min(np.max(errors, axis=0)) - alt["visibility_margin"]) < 1e-10
    assert alt["minimum_max_angle"] > 0.357 and alt["visibility_margin"] > 0.00169
