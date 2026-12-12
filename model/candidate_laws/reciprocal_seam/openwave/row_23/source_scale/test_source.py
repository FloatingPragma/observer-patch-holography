"""Independent voltage recurrence, line strengths, metrology and nonlinear control."""

from fractions import Fraction as F
import json
import numpy as np
import pytest
from . import study as m

d = json.loads(m.FILE.read_bytes())


@pytest.fixture(scope="module")
def chart():
    t, c, A, D, _, sha = m.base.src.chart(1)
    assert sha == d["archive_sha256"]
    return (
        t,
        c.toarray(),
        A,
        D.toarray(),
        t.seams.index((9, 37)),
        t.seams.index((20, 78)),
    )


def test_receipt():
    m.check(m.run(), d, m.TOL)


def test_price_and_flow(chart):
    _, c, A, D, i, j = chart
    X, Y = 3 * D[:, i], D[:, j]

    def billing(q):
        u = np.linalg.lstsq(D, q, rcond=None)[0]
        return u @ u / 18, u[j] / 9 + 1 / 18

    q = np.zeros(80)
    q[[6, 11, 78]] = 1
    q[9] = -3
    assert abs(billing(q)[0] - float(F(d["floor"]))) < 1e-13
    for r, z in enumerate([q, q + X]):
        assert abs(billing(z)[1] - d["work"][r] / m.U) < 1e-12
    for r, z in enumerate([q, q + Y]):
        assert abs(billing(z + X)[0] - billing(z)[0] - float(F(d["gaps"][r]))) < 1e-13
    # Full price at a later count as a sum of electric observations.
    E = np.eye(105)[j]
    face = np.zeros(27)
    phase = 0
    for n in range(101):
        for row in d["tests"]:
            if row["age"] != n:
                continue
            raw = np.array(row["visitor"]) @ np.array([1, 1j]) / m.U
            assert abs(np.angle(raw[1] / raw[0]) - phase) < 2e-12
            assert abs(row["predicted"] / m.U - phase) < 2e-12
        phase -= E[i] / 18
        face -= (c.T @ E) / (3 * A)
        E += c @ face / 3


def test_gain(chart):
    _, c, A, _, i, j = chart
    K = (c / A) @ c.T
    lam, v = np.linalg.eigh(K)
    v = v[:, lam > 1e-9]
    f = -v[i] * v[j] / 18
    assert max(abs(np.array(d["lines"]) / m.U - f)) < 1e-12
    assert abs(f.sum() * 6 - float(F(d["static"]))) < 1e-12
    assert abs(np.dot(f, np.array(d["alternate_gain"]) / m.U - 1)) < 1e-12
    assert abs(d["tests"][2]["altered"] - d["tests"][2]["observed"]) > 5.6e-5 * m.U
    # Allow rounding of any platform's BLAS.
    assert abs(float(F(d["certificate"]["commutator"])) - K[i, i] / 54) < 1e-12
    assert 0 <= np.sin(11 / 540) ** 2 / 24 - d["certificate"]["frame_pp12"] / m.U < 1e-12


def test_joint_bounds():
    r = np.log(1600) / d["attempts"]
    for s in d["signs"]:
        mean = 2 * s["success"] / d["attempts"] - 1
        vis = s["visibility"] / m.U
        assert abs(vis - mean) < np.sqrt(2 * r)
        assert s["clicks"] == 0
        assert abs(2 * s["marked"] / d["attempts"] - 1) < 0.003
        # Upper signal possible at the stated loss threshold using the
        # complement and coherent off-block matrix norm.
        floor = s["lower"] / m.U
        max_mean = vis * (2 * floor - 1 + r) + r + 2 * np.sqrt(r * (1 - vis**2))
        assert max_mean <= mean - np.sqrt(2 * r) + 2e-12
        assert floor > 0.9989
    assert d["overlap"][1][-1] / m.U > 0.998


def test_reflection():
    # Exact one-mode number amplitudes at the four relevant indices, then
    # compare the reflected component of the output at the stay address.
    prev = json.loads(m.previous.FILE.read_bytes())
    p = np.array(prev["powers"]) / m.U
    R = np.exp(-1j * np.arcsin(np.array(prev["prices"]) / m.U / 6))
    a = np.sqrt(p)
    k = (R - 1) * a
    phase = np.exp(1j * np.imag(a @ (R * a)) - 0.5 * k.conj() @ k)
    for src, pstay in zip(d["held"], d["stay"], strict=True):
        trg = set(d["held"][1])
        h = phase
        for j in range(1, 27):
            if j in trg and j in src:
                h *= 1 - abs(k[j - 1]) ** 2
            elif j in trg:
                h *= k[j - 1]
            elif j in src:
                h *= -k[j - 1].conjugate()
        for cost in d["gaps"]:
            coeff = float(trg == set(src)) - h * np.exp(-1j * float(F(cost)) / 6)
            prob = (1 + abs(coeff) ** 2 - 2 * coeff.real * float(trg == set(src))) / 2
            assert abs(prob - pstay / m.U) < 2e-12
