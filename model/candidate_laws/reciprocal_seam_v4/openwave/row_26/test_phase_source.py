"""Polynomial sign, modal moments and local detector checks on the colour guide."""

import json
import numpy as np

from . import action_probe as a, phase_source as p
from .history_check import compare


def test_unwrapped_half_plane():
    t, perm = a.traced(6)
    coeff = a.matrices(t, np.argsort(np.array(perm), axis=1))
    c = t.sum(1)
    assert np.array_equal(coeff[0], c[0] * p.F)
    assert np.array_equal(coeff[1], c[1] * p.F - 1j * c[0] * p.F @ p.Q)
    z = a.cprod(coeff, c.conj())
    h = 1j * (z - z.conj().transpose(0, 2, 1))
    assert not h.sum(2).any()
    # Ground one component. The deleted constant direction is exactly null.
    u = h[:, :5, :5]
    real = np.concatenate(
        [np.concatenate([u.real, -u.imag], 2), np.concatenate([u.imag, u.real], 2)], 1
    )
    block, _ = a.bernstein(real.reshape(25, -1))
    assert not block[-1].any()
    for row in block[:-1]:
        # Fraction-free elimination certifies all leading principal minors.
        x = row.reshape(10, 10)
        assert np.array_equal(x, x.T)
        prev = 1
        while len(x):
            k = x[0, 0]
            assert k > 0
            y = k * x[1:, 1:] - x[1:, :1] * x[:1, 1:]
            assert not (y % prev).any()
            x = y // prev
            prev = k


def test_exact_modal_table():
    eye = p.s.EYE
    f = p.F
    d = 2j * (f - f.conj().T)
    q = p.Q
    x, y = np.diag(eye[0]), np.diag(eye[1])
    odd = [a if i % 2 else p.s.A.conj().T @ a @ p.s.A for i, a in enumerate(p.s.P)]
    # Independent local formula for the endpoint derivative.
    direct = 2 * (p.s.P[0] + p.s.P[-1]).astype(complex)
    for j in range(1, 5):
        k = j if j % 2 else j - 1
        r = p.s.T[k]
        direct += p.s.P[k] + 2 * r.conj().T @ p.s.P[2 * j - 1 - k] @ r
    assert np.array_equal(q, direct)
    assert not (q @ f - f @ q).any()
    for degree, rank in zip([0, 1, 3, 4], [1, 2, 2, 1], strict=True):
        w = eye.copy()
        scale = 1
        for j in [0, 1, 3, 4]:
            if j != degree:
                w = w @ (d - j * eye)
                scale *= degree - j
        assert not (w @ (d - degree * eye)).any()
        assert np.trace(w) == rank * scale
        assert np.trace(w @ q) == [0, 5, None, 7, 4][degree] * scale
        if degree == 1:
            err = [30 * x - 10 * eye + 2 * q, 6 * y - eye]
            freq, den = [1, 3, 4, 3, 1], 30
        elif degree == 3:
            err = [21 * x - 7 * eye + q, 42 * y + 7 * eye - 4 * q]
            freq, den = [1, 1, 0, 1, 1], 14
        else:
            err = [6 * x - eye, 6 * y - eye]
            freq, den = [1, 0, 1, 0, 1], 12
        err.extend(den * op - k * q for op, k in zip(odd, freq, strict=True))
        for e in err:
            assert np.trace(w @ e) == 0 and np.trace(w @ q @ e) == 0


def test_detector():
    r = p.read()
    compare(r, json.loads(p.OUT.read_bytes()))
    first, second = r["matched"]
    assert 0.10693 < r["matched_difference"] < 0.10694
    for key in ["q", "pressure", "repeat", "at_288", "held_moment"]:
        assert np.allclose(first[key], second[key], rtol=0, atol=1e-13)
    assert first["at_291"] - second["at_291"] > 0.169
    assert np.isclose(
        r["stationary"]["inner"]["phase"] - r["stationary"]["dephased"]["phase"],
        np.pi / 12,
    )

    def phasor(v):
        return v[0] - v[2] + 1j * (v[1] - v[3])

    observed = []
    for name, angle in zip(p.NAMES[1:], p.PHASE[1:], strict=True):
        data = r["per_mode"][name]
        start, first, held = map(phasor, data["hits"])
        assert abs(start) > 0.15
        assert abs(first / start - np.exp(1j * angle)) < 1e-12
        assert abs(held - first**2 / start) < 1e-12
        observed.append(first / start)
    assert abs(observed[2] ** 5 / (observed[0] * observed[3]) ** 4 - 1j) < 1e-12
    changed = r["per_mode"]["alternating"]["full_swap"]
    assert (
        abs(changed[2][0] - 1 / 3) < 1e-12
        and r["per_mode"]["alternating"]["hits"][2][0] < 1e-24
    )
