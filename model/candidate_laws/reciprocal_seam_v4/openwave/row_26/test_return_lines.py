"""Replay the two signed settings on all six qutrits, then check the inverse."""

import json

import numpy as np
import sympy as sp

from ... import charts
from . import return_lines as r
from . import six_radii as s


def test_local_quadratures_and_block():
    # Use actual complex booked projectors, without a marker-sector reduction.
    p = charts.booked_generators()[0, :3, :3]
    _, v = np.linalg.eigh(p)
    a, b = v[:, -1], v[:, -1].conj()
    assert np.linalg.norm(p @ b) < 1e-14
    h = (a + b) / np.sqrt(2)
    for altered in (False, True):
        predicted = np.array(r.passes(altered), dtype=float)
        for column, sign in enumerate((1, -1)):
            pulse = charts.pulse(0, sign * np.pi / 6)[:3, :3]
            state = pulse @ h
            sign_cal = np.vdot((b + 1j * a) / np.sqrt(2), state)
            assert abs(abs(sign_cal) ** 2 - (0.5 + sign / 4)) < 1e-14
            for _ in range(5):
                state = np.multiply.outer(state, b)
            for pair in predicted:
                hit = h.conj() @ state.reshape(3, -1)
                assert abs(np.vdot(hit, hit) - pair[column]) < 1e-14
                for edge in (1, 3, 0, 2, 4):
                    state = (state + 1j * state.swapaxes(edge, edge + 1)) / (1 + 1j)
                if altered:
                    state = state @ (np.eye(3) - 2 * p).T


def test_unique_measure():
    data = r.report()
    assert json.loads(r.OUT.read_bytes()) == data
    assert data["chart"] == json.loads(s.OUT.read_bytes())["chart"]
    m = r.decode(r.passes())
    poly, lines, held = r.recover(m[:-1])
    assert held == m[7] == (15 - 3 * sp.I) / 64
    assert data["determinant"] == "1/32768" and data["inverse_trace"] == "1548"
    assert 20 * 1548 < 32000
    assert sum(map(abs, sp.Poly(poly, r.Z).all_coeffs())) < 27
    assert 2 * 27 * 0.001 + 4 * 26 * 1e-6 < 0.055
    assert (poly - sp.prod(r.Z - z for z in lines)).expand() == 0
    for j, a in enumerate(m):
        assert sum(w * z**j for z, w in lines.items()).expand() == a
    # Compare against the independent mode-by-mode launches and endpoint hits.
    panel = json.loads(r.phases.OUT.read_bytes())["per_mode"]
    assert len(lines) == len(panel) == 6
    for name, phase in zip(r.phases.NAMES, r.phases.PHASE, strict=True):
        z = np.exp(-1j * phase)
        (weight,) = [w for x, w in lines.items() if abs(complex(x) - z) < 1e-13]
        assert abs(float(weight) - panel[name]["at_288"]) < 1e-13
    assert sum(lines) / 6 == r.evolution().trace() / 6 != m[1]


def test_hidden_reflector_and_material():
    original, changed = r.passes(), r.passes(True)
    assert changed[:6] == original[:6]
    assert r.decode(changed)[6] - r.decode(original)[6] == -sp.I / 16
    assert changed[6][0] - original[6][0] == sp.Rational(1, 64)
    # A pure one-marker population has no cross-sector local coherence.
    # Dephasing the pilot at launch likewise kills the signal at every stop.
    # Independent contraction after projecting the full words onto the plus ray.
    basis = np.eye(729)[:, 3 ** np.arange(5, -1, -1)]
    basis = basis.reshape((3,) * 6 + (6,))
    for _ in range(8):
        passed = (basis[0] + basis[1]).reshape(-1, 6) / np.sqrt(2)
        np.testing.assert_allclose(passed.conj().T @ passed, s.EYE / 2, atol=1e-14)
        for edge in (1, 3, 0, 2, 4):
            basis = (basis + 1j * basis.swapaxes(edge, edge + 1)) / (1 + 1j)
    launches = dict(s.launches())
    for name, q in (("outer", 3.5), ("dephased", 8 / 3)):
        assert abs(sum(s.scores(launches[name])[0]) - q) < 1e-14
