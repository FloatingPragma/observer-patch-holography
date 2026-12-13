"""Independent propagation of the two releases and pulse in 26 oscillator modes."""

from fractions import Fraction as F
from itertools import pairwise
import json

import numpy as np
import pytest

from model.candidate_laws.reciprocal_seam.openwave.row_04.quantum_flight import launch
from model.candidate_laws.reciprocal_seam.openwave.row_13.uniform_release import measure
from model.candidate_laws.reciprocal_seam.openwave.row_14.release_standard import study


def read(name):
    return json.loads((study.HERE / name).read_bytes())


def test_receipt():
    assert study.run() == read("result.json")


def displacement(a, b):
    """Phase of D(a)|b> relative to |a+b>."""
    return np.exp(1j * (np.conj(b) * a).sum(axis=-1).imag)


def overlap(a, b):
    return np.exp(
        -0.5 * (abs(a - b) ** 2).sum(axis=-1) + 1j * (np.conj(a) * b).sum(axis=-1).imag
    )


@pytest.mark.parametrize("cls", ["neutral", "positive"])
def test_phase_and_impulse(cls):
    receipt = read("result.json")
    f, _ = launch.complete()
    src, g = study.support.source()
    spec = src[cls]
    pre = read("../../row_13/gradient_release/impulses.json")
    post = read("../../row_13/uniform_release/word.json")
    words = np.array([r["q"] for r in spec["rows"]])
    address = spec["sites"]
    start = np.zeros(80)
    start[[0, 9]] = -3
    start[[3, 16, 7, 8, 6, 11]] = 1
    terminal = words @ np.eye(80)[address]
    path = measure.columns(g, measure.opening_tree(g), range(80))
    path = path[:, [sorted(g.edges).index(e) for e in f.edges]]
    released = np.zeros((81, 26), complex)
    for t in range(-10, 11):
        if t <= 0:
            released -= (
                f.write @ f.c @ (start[pre["sites"]] @ np.array(pre["impulses"][-t]))
            )
        if t == 0:
            released += (terminal - start) @ path @ f.write.T
        if t >= 0:
            released += (
                terminal[:, post["addresses"]]
                @ np.array(post["post"][t])
                @ f.c.T
                @ f.write.T
            )
        if t != 10:
            released *= f.phase

    def cost(z):
        return abs(z) ** 2 @ (2 * f.nu)

    # The bound is attained; allow rounding of the floating-point cost.
    assert cost(released).max() <= float(F(spec["residual_radius"])) ** 2 / 18 * (1 + 1e-9)
    # The star is a pure gradient, addressed only to the four new stocks.
    star = np.array([int(b == 32) - int(a == 32) for a, b in f.edges])
    assert star @ star == 3 and not np.any(star @ f.c)
    assert np.max(abs(f.write @ star)) < 1e-13
    J = np.zeros(105)
    for a, b in pairwise(receipt["circuit"]):
        J[f.edges.index(tuple(sorted((a, b))))] = np.sign(a - b)
    pulse = f.write @ J
    target = f.edges.index((10, 36))
    i, j = address.index(10), address.index(36)
    d = words[:, j] - words[:, i]
    sample = np.flatnonzero(d)
    assert len(sample) == 54 and np.mean(d[sample] ** 2) == int(
        receipt[cls]["mean_square_nonzero"]
    )
    y = words.copy()
    y[:, [i, j]] = words[:, [j, i]]
    other = np.array([words.tolist().index(q) for q in y.tolist()])
    stroke = d[:, None] * f.write[:, target]
    for row in receipt["readings"]:
        n = row["wait"]
        a = released * f.phase**n
        b = a[other]
        k = pulse * f.phase**n
        plus, minus = a + k, a - k
        np.testing.assert_allclose(
            (cost(plus) + cost(minus)) / 2 - cost(a), 1 / 3, atol=1e-13
        )
        # Gradient changes from transposition agree for + and - pulses.
        delta = (
            (cost(plus + stroke) - cost(plus)) - (cost(minus + stroke) - cost(minus))
        ) / 2
        np.testing.assert_allclose(delta, d / 4 * float(F(row["work4"])), atol=1e-13)

        def pointer(k):
            return (
                displacement(k, a)
                / displacement(k, b)
                * displacement(stroke, a + k)
                * overlap(b + k, a + k + stroke)
            )

        quiet = pointer(np.zeros(26))
        expected = np.exp(1j * d / 4 * float(F(row["phase4"])))
        assert abs(quiet).min() > 0.96
        np.testing.assert_allclose(pointer(k) / quiet, expected, atol=1e-13, rtol=0)
        np.testing.assert_allclose(
            pointer(-k) / quiet, expected.conj(), atol=1e-13, rtol=0
        )


def test_rank_and_resolution():
    # Frame singular values in the free oscillator calibration. The exact
    # prime certificate is distinct from this numerical conditioning check.
    f, _ = launch.complete()
    modes = f.phase ** np.arange(512)[:, None]
    src = modes * (f.write @ f.c[:, 16])
    receiver = np.conj(modes) * f.write[:, f.edges.index((10, 36))]
    for z, lower in [(src, 0.0407), (receiver, 0.0052)]:
        s = np.linalg.svd(np.c_[z.real, z.imag], compute_uv=False)
        assert min(s) > lower
    assert read("result.json")["phase_hankel"]["determinant_mod"] != 0


def test_independent_exact_rank():
    import sympy as sp
    from scipy.linalg import hankel

    f, _ = launch.complete()
    receipt = read("result.json")
    p = receipt["phase_hankel"]["prime"]
    assert sp.isprime(p)
    inv3 = pow(3, -1, p)
    C = f.c.astype(np.int64)
    e = C[:, 16].copy()
    b = np.zeros(len(f.area), np.int64)
    weight = np.array([2 * pow(round(a * 6), -1, p) % p for a in f.area])
    values = []
    s = f.edges.index((10, 36))
    for _ in range(103):
        values.append(int(e[s]))
        b = (b - weight * (C.T @ e)) % p
        e = (e + inv3 * (C @ b)) % p
    phases = np.r_[0, np.cumsum(values[:-1])] * pow(54, -1, p) * 4 % p
    M = sp.Matrix(hankel(phases[:52], phases[51:]))
    assert (
        int(M.det(method="domain-ge")) % p == receipt["phase_hankel"]["determinant_mod"]
    )
