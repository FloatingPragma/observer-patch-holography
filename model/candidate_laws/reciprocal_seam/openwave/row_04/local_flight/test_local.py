"""Independent probe, propagation, contamination and sensitivity checks."""

from fractions import Fraction as F
import json
import numpy as np
import pytest
from scipy.special import roots_laguerre, roots_jacobi, eval_laguerre, j0

from model.candidate_laws.reciprocal_seam.openwave.row_04.local_flight import local as l


@pytest.fixture(scope="module")
def rig():
    t, c, a, _, _, _ = l.src.chart(1)
    f = l.Field(c.toarray(), a, t.seams, 1)
    e = t.seams.index(l.PAIR)
    return f, e, l.decode(*l.pulse_bank(f, e))


def test_pulse_and_sharp_traces(rig):
    f, e, (g, j, cross) = rig
    E = np.zeros(len(f.edges))
    flux = -18 * f.c[e] / 4
    _, _, observed = l.pulse_bank(f, e)
    for t in range(len(observed)):
        assert abs(E[e] - observed[t]) < 2e-11
        flux -= (f.c.T @ E) / 3
        E += f.c @ (flux / f.area) / 3
    assert np.linalg.matrix_rank(j) == 52
    assert np.linalg.matrix_rank(g[:-1, :-1]) == 51
    receiver = f.phase ** l.SLOTS[:, None] * f.field[e]
    np.testing.assert_allclose(
        j, (receiver @ receiver.conj().T).imag, atol=1e-10, rtol=0
    )
    for pair in [(1, 3), (10, 11), (25, 66)]:
        trace = l.sharp(f, pair, e)
        i, y = l.first_read(f, pair, e)
        assert max(abs(trace[:i])) < 1e-15 and abs(trace[i] - float(F(y))) < 1e-13
        for n in l.src.WAITS:
            np.testing.assert_allclose(
                cross[n] @ np.linalg.solve(g, trace[l.SLOTS]),
                trace[l.SLOTS + n],
                atol=1e-10,
                rtol=0,
            )


def test_local_pointer_order_and_error(rig):
    f, e, (g, j, cross) = rig
    rng = np.random.default_rng(783)
    n = 150
    m = f.phase ** l.SLOTS[:, None] * f.field[e]
    a, b = l.arms(f, (1, 3))
    target = f.phase**n * (a - b) / np.linalg.norm(a - b)
    h = l.sharp(f, (1, 3), e)[l.SLOTS]
    perturb = rng.uniform(-l.TOL / 2, l.TOL / 2, j.shape)
    z = l.calibration(
        g + perturb + perturb.T,
        j + perturb - perturb.T,
        cross[n] + perturb,
        h + perturb[0],
    )
    for signal in [True, False]:
        weights, sign = l.setting(z, rng, signal)
        assert abs(sign) == 1 and np.linalg.norm(weights) < 136
        v = m.conj().T @ weights
        contrast = abs(np.vdot(target, v)) / np.linalg.norm(v)
        assert abs(contrast - int(signal)) < 1e-7

        # Ordered product of coherent displacements on each arm.
        def arm(sgn):
            amp = a.copy()
            phase = 0.0
            for impulse in (-0.5j * sgn * weights[:, None]) * m.conj():
                phase += np.vdot(amp, impulse).imag
                amp += impulse
            return amp, phase

        x, c = arm(1)
        y, d = arm(-1)
        observed = np.exp(
            1j * (c - d) + np.vdot(y, x) - 0.5 * (np.vdot(x, x) + np.vdot(y, y))
        )
        expected = np.exp(-0.5 * np.vdot(v, v) - 2j * np.vdot(v, a).real)
        assert abs(observed - expected) < 1e-11


def test_integrated_qubit_signs(rig):
    # Angle and radius integration of the actual pointer characteristic.
    f, e, (g, j, cross) = rig
    rho, w = roots_laguerre(32)
    v, wv = roots_jacobi(24, 23, 0)
    wv /= sum(wv)
    data = json.loads((l.HERE / "result.json").read_text())
    for row in data["records"]:
        pair = tuple(row["owners"])
        n = 1024
        H = l.sharp(f, pair, e)[l.SLOTS]
        frame = l.calibration(g, j, cross[n], H)
        Q = (f.phase ** l.SLOTS[:, None] * f.field[e]).conj().T @ frame
        a, b = [f.phase**n * x for x in l.arms(f, pair)]
        ab = np.exp(np.vdot(a, b) - np.vdot(a, a))
        angle = np.arange(64) * np.pi / 32
        unit = Q[:, 0, None] * np.cos(angle) + Q[:, 1, None] * np.sin(angle)
        x, y = unit.conj().T @ a, unit.conj().T @ b
        u = np.sqrt(rho[:, None])
        raw = (np.cos(2 * u * x.real) + np.cos(2 * u * y.real)) / 2 - (
            ab * np.cos(u * (x.conj() + y))
        ).real
        pct = w @ ((1 - rho) * raw.mean(1)) / (1 - ab.real)
        assert abs(pct / l.W1 - row["one_sign"]) < 2e-10
        power = np.sum((Q[:, 2:].conj().T @ a).real ** 2)
        outside = w @ j0(2 * np.sqrt(power * rho[:, None] * (v + 1) / 2)) @ wv
        assert abs(outside / l.W0 - row["empty_sign"]) < 2e-10


def test_counts_and_controls(rig):
    f, e, (g, j, cross) = rig
    y, w = roots_laguerre(32)
    for n in range(25):
        p = eval_laguerre(n, y)
        assert abs(w @ p - int(n == 0)) < 1e-11
        assert abs(w @ ((1 - y) * p) - int(n == 1)) < 1e-11
    # A single added quantum in an orthogonal direction passes the first bank exactly.
    assert l.bounds(1 / l.W1, 0.48)[0] == 0
    with pytest.raises(np.linalg.LinAlgError):
        l.calibration(g * 0, j * 0, cross[0] * 0, np.zeros(52))
    for pair in [(0, 3), (0, 4)]:
        np.testing.assert_allclose(
            abs(l.sharp(f, pair, e)), abs(l.sharp(f, (1, 3), e)), atol=2e-12
        )
    for r in json.loads((l.HERE / "result.json").read_text())["records"]:
        assert r["lower"] > 0.951 and r["marked_upper"] < 0.019
        assert r["missed_wait_upper"][1] > 0.94
        assert max(r["missed_wait_upper"][2:]) < 0.418
        assert r["wrong_source_upper"] < 0.053


def test_replay():
    assert l.run() == json.loads((l.HERE / "result.json").read_text())
