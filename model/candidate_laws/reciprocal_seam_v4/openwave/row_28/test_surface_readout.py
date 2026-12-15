"""Verify the receiver settings and responses separately from the scalar forecast."""

import json
import numpy as np
import pytest

from . import surface_readout as s, test_return_limit as prior


@pytest.fixture(scope="module")
def tape():
    return s.guide.tapes(s.guide.HORIZON)


@pytest.mark.parametrize("field", [0, -1])
def test_held_clock_against_full_release(field, tape):
    key, _ = s.r.v.find(s.r.md.GROUP)
    u, lower, v, _ = s.return_limit.rf.apparatus(key, field)
    sign = s.r.pure(s.r.Q[:, 0])
    for _ in range(6):
        sign = prior.backward(u, v, lower, sign, 256)
    inputs = s.recording(key, field)
    for shift, record in zip(s.SHIFTS, inputs, strict=True):
        x = s.c.t.ANCHOR + shift * s.c.DIRECTION
        assert np.max(abs(record[4:8] - x)) < 1e-9
        expected = np.trace(sign @ s.c.t.prepare(x)).real
        assert abs(expected - record[8]) < 1e-9
    saved = json.loads(s.OUT.read_bytes())
    for src in (s.local_gain.OUT, s.return_limit.OUT, s.guide.OUT):
        assert s.sha256(src.read_bytes()).hexdigest() == saved["input_sha256"][src.name]
    d = s.panel(key, field, tape)
    stored = saved["fields"][str(field)]
    for k in ["initial_comparisons", "response", "analytic_check", "minmax_lags"]:
        np.testing.assert_allclose(stored[k], d[k], atol=1e-7, rtol=0)
    assert abs(d["central"]["inferred_slope"] - 2) < 0.00012
    assert abs(d["immediate"]["inferred_slope"] - 3) < 0.0002
    assert d["central"]["seventh_relative_error"] < 0.001
    assert d["maximum_relative_error"] < 0.00055
    assert d["independent_clock_calibration"] is None
    ten = d["ten_probes"]
    assert np.max(abs(ten["metric"] - 4 * s.c.t.ap.ETA)) < 0.00044
    assert abs(ten["coefficient"] - 1) < 0.000071
    assert ten["held_slope_error"] < 1e-8
    assert abs(ten["displaced_common"] - ten["displaced_reversed"]) > 1.99
    np.testing.assert_allclose(
        stored["ten_probes"]["pairs"], ten["pairs"], atol=1e-8, rtol=0
    )


def test_lag_interpolation_and_angular_measure():
    normal, weights = s.directions(16)
    np.testing.assert_allclose(
        normal.T @ (weights[:, None] * normal), np.eye(3) / 3, atol=1e-12
    )
    assert abs(weights.sum() - 1) < 1e-12
    values = s.guide.theory(20)
    lags = np.array([-7.5, 7, 8, 7.5])
    a, b, c, d = s.mixed_lag(values, lags)
    assert a == d.conjugate() and abs(d - (b + c) / 2) < 1e-14
    with pytest.raises(ValueError):
        s.mixed_lag(values, np.array([1.0, 7.0]))


def test_calibration_and_sign_resolution(tape):
    # Exact settings apart from the stated component errors. All trigger events counted.
    data = json.loads(s.OUT.read_bytes())
    readings = s.guide.read(tape)
    e = 1e-10
    first = 4 * e
    second = 4 * np.sqrt(2) * e
    err = abs(readings[:, 0]) * second + abs(readings[:, 1]) * first + first * second
    for f in data["fields"].values():
        rec = np.array(f["initial_comparisons"])
        assert f["max_lag_rounding"] + 2 * s.N * 1226e-8 < 0.25
        g = 2 * rec[:, 8]
        phases = s.plan(rec)
        change = 2e-6
        a = s.stopped(s.guide.ordered(tape), phases)
        b = s.stopped(err, phases)
        drift = (g[0] + g[1:]) * change + change**2
        worst = (
            np.pi
            * s.N**2
            * (
                abs(a).mean(axis=1) * drift
                + (g[0] + change) * (g[1:] + change) * b.real.mean(axis=1)
            )
        )
        assert np.max(worst / np.abs(f["response"])) < 0.00004
        assert np.max(worst) < 0.006
        t = f["central"]["inferred_slope"]
        x, y = worst[0] + worst[1], sum(worst[:4])
        assert (15 * x + t * y) / (abs(f["central"]["even_difference"]) - y) < 0.001


def test_shared_rounding_and_ten_pair_resolution(tape):
    # One offset for every cut of one angular mode, common across endpoints.
    w = s.guide.ordered(tape)
    phases = np.array([12.125, 41.75, 25.625, 34.125])
    offsets = (np.arange(8) + 0.5) / 8
    times = np.floor(phases[:, None] + offsets)
    cov = np.zeros((len(phases), len(phases)), complex)
    for a, b in np.ndindex(cov.shape):
        diff = (times[a] - times[b]).astype(int)
        cmp = (
            np.full(len(diff), (w[0].real + w[1].real) / 2)
            if a == b
            else s.guide.smooth(w, abs(diff))
        )
        cov[a, b] = np.where(diff < 0, cmp.conj(), cmp).mean()
        if a != b:
            assert (
                abs(cov[a, b] - s.mixed_lag(w, np.array([phases[a] - phases[b]]))[0])
                < 1e-14
            )
    assert np.linalg.eigvalsh(cov).min() > 0

    normals, weights = s.directions(16)
    info = json.loads(s.OUT.read_bytes())
    # Absolute errors allowed on four-word rates, triggers, X,Y signs, respectively.
    e_word, e_gate, e_sign = 1e-10, 1e-6, 1e-10
    n = 2048
    dlag = 2 * n * (1 + np.sqrt(3)) * 1226 * e_word
    z = s.guide.read(tape)
    u, v = 4 * e_sign, 4 * np.sqrt(2) * e_sign
    product_error = abs(z[:, 0]) * v + abs(z[:, 1]) * u + u * v
    ref = s.c.t.ANCHOR
    probes = [
        ref + sign * s.c.t.STEP * uvec for uvec in s.c.t.probes() for sign in (1, -1)
    ]
    key, _ = s.r.v.find(s.r.md.GROUP)
    for f, panel in info["fields"].items():
        rec = s.recording(key, int(f), [ref, *probes])
        cut = rec[:, 4, None] - rec[:, 5:8] @ normals.T
        lag = n * abs(cut[1:] - cut[:1])
        assert dlag < 1 and lag.min() > 4 and lag.max() + 3 < len(w)
        # A linear interpolation perturbed by less than one step uses at most
        # the four knots below. Bound each piece by its own derivative.
        knots = np.floor(lag).astype(int)[..., None] + np.arange(-1, 3)
        kernel = s.guide.smooth(w, knots)
        delta_w = s.guide.smooth(product_error, knots).max(-1) + dlag * abs(
            np.diff(kernel, axis=-1)
        ).max(-1)
        gain = 2 * rec[:, 8]
        nominal = gain[0] * gain[1:]
        change = (gain[0] + gain[1:]) * 2 * e_gate + 4 * e_gate**2
        err = (
            np.pi
            * n
            * n
            * (
                (nominal + change) * (delta_w @ weights)
                + change * (abs(kernel).max(-1) @ weights)
            )
        )
        out = np.abs(np.asarray(panel["ten_probes"]["pairs"]).ravel())
        assert (err / out).max() < 0.0001
