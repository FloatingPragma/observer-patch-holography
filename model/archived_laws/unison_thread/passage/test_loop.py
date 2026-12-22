"""Check the longitudinal phase on an earlier ordinary delivery, without signs."""

import numpy as np

from ...chime import ports, sphere
from ...unison_loom import connection
from ...unison_weave.law import PLUS, TEST, setup
from ..turnaround import forecast
from . import phase, phase_check, read, settle


def _potentials(info):
    """Solve directly from each home's changes, with mean-zero potentials."""
    n, writes = len(info["faces"]), info["passes"]
    c = sphere._codes(info).astype(int).reshape(n, writes, 3)
    u, v, x = (c // m % 3 for m in (27, 9, 3))
    delta = x - u
    vacuum = np.where((u == 0) | (v == 0), delta, 0)
    double = np.where((u == 2) | (v == 2), delta, 0)
    # Both discrepancies meet on cancellation, so count neither as moving.
    cancelled = abs(u - v) == 2
    vacuum[cancelled] = double[cancelled] = 0
    sources = np.stack([d.sum(2).cumsum(1) for d in (delta, vacuum, double)], axis=2)
    np.testing.assert_array_equal(sources[:, :, 0], x[:, :, -1] - u[:, :1, 0])
    assert not sources.sum(0).any()
    lap = 3 * np.eye(n)
    lap[np.arange(n)[:, None], info["neighbors"]] = -1
    potential = np.linalg.solve(lap + 1 / n, sources.reshape(n, -1)).reshape(
        n, writes, 3
    )
    # The first kicks enter the links used on the second write.
    drift = np.zeros_like(potential)
    drift[:, 1:] = potential[:, :-1].cumsum(1) / 3
    return drift, potential, delta


def test_gradient_cancels_on_loops():
    info, tape = settle.read("L2-1552001")[:2]
    drift, potential, delta = _potentials(info)
    mesh = connection.Mesh(info)
    low, high = mesh.ends.T
    axes = setup(info)[-1]
    angle = (tape["lo"][0] - tape["hi"][0]) / np.sqrt(12)
    a = np.expm1(1j * angle[:, None, None])
    links = np.eye(5) + a * ports.P[axes] + a.conj() * ports.Q[axes]
    electric = np.zeros_like(links)
    stripped, residual = links.copy(), electric.copy()
    charges = np.array([1 / 3] * 3 + [-1 / 2] * 2)
    previous = np.zeros(len(low))
    for t, lab in enumerate(tape["lab"]):
        loops, force = mesh.evaluate(links)
        reduced, other = mesh.evaluate(stripped)
        np.testing.assert_allclose(reduced, loops, atol=1e-10, rtol=0)
        np.testing.assert_allclose(other, force, atol=1e-10, rtol=0)
        shift = drift[low, t, 0] - drift[high, t, 0]
        factor = np.exp(-1j * shift[:, None] * charges)
        np.testing.assert_allclose(
            links * factor[:, None], stripped, atol=1e-10, rtol=0
        )
        if t == 1:
            # Reverse the orientation of the largest gradient on just one seam.
            bad = stripped.copy()
            e = np.argmax(abs(shift))
            bad[e] *= factor[e].conj() ** 2
            changed = np.max(abs(mesh.loops(bad) - loops), axis=(1, 2))
            assert np.count_nonzero(changed > 1e-7) == 2
        slot = (lab[low] == high[:, None]).argmax(1)
        gain = delta[low, t, slot]
        long = potential[low, t, 0] - potential[high, t, 0]
        links, electric = mesh.step(links, electric, gain, force)
        stripped, residual = mesh.step(
            stripped, residual, gain - (long - previous), other
        )
        np.testing.assert_allclose(
            electric - residual, long[:, None, None] * connection.Y, atol=1e-10, rtol=0
        )
        previous = long


def test_path_telescopes_within_each_write():
    info, tape = settle.read("L2-1552001")[:2]
    drift, _, _ = _potentials(info)
    rows = read.select(info, tape["lab"])
    sequences = forecast.transforms(info, tape, rows)
    gain, _, angles, _ = phase.exposure(info, tape)
    _, _, direct = phase_check.predictions(info, tape, rows)
    errors, missed = [], []
    for r, seq, ref in zip(rows, sequences, direct, strict=True):
        places = np.array(r["closes"])
        t = np.arange(r["t"])
        # Sum of all oriented crossings within a write depends only on its ends.
        phi = (drift[places[:-1], t] - drift[places[1:], t]).sum(0)
        other = 1 if r["q"] > 0 else 2
        np.testing.assert_allclose(
            phase.angles(r, angles), (5 / 6) * phi[[0, other]], atol=1e-11, rtol=0
        )
        v = PLUS
        for _, gate, _ in seq:
            v = gate @ v
        detector = TEST[r["j"] % 2]

        def p(offset):
            # Retain both block phases, including the common phase.
            shifted = v.copy()
            shifted[:3] *= np.exp(1j * offset / 3)
            shifted[3:] *= np.exp(-1j * offset / 2)
            return abs(detector.conj() @ shifted) ** 2

        for key, offset in (
            ("nominal", 0),
            ("p", (gain - 1) * phi[0]),
            ("none", -phi[0]),
            ("other", -phi[other]),
        ):
            assert abs(ref[key] - p(offset)) < 1e-10
            assert abs(ref[key] - phase.hand(seq, r["j"])(5 * offset / 6)) < 1e-10
        errors.append(abs(ref["none"] - p(phi[0])))
        cancelled_at = r["cancel"][2]
        if cancelled_at != r["j"]:
            tail = drift[cancelled_at, t[-1], 0] - drift[r["j"], t[-1], 0]
            missed.append(abs(ref["none"] - p(-phi[0] + tail)))
    # Two deliberately wrong readers. A reversed phase and a dropped neutral tail.
    assert max(errors) > 1e-4
    assert len(missed) == 2 and max(missed) > 1e-4
