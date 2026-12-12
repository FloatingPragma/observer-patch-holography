"""Check the native frame, sharp cancellation control and frequency bounds."""

import json
from math import log, sqrt
from fractions import Fraction as Q

import numpy as np
from scipy.optimize import brentq

from model.candidate_laws.reciprocal_seam.coupled import electric_audit
from . import read as r


def test_census_and_setting_weights():
    expected = json.loads((r.HERE / "record.json").read_bytes())
    assert r.record() == expected
    c, _ = r.op.counts()
    groups, residual = r.subset(c)
    _, coeff = r.pair.weights()
    weights = np.array([[float(r.op.real(x).mid) / 12 for x in row] for row in coeff])
    for key, y in zip(
        ("full", "known_load", "complement"),
        (np.concatenate([groups, residual]), groups, residual),
        strict=True,
    ):
        n = y[..., 0]
        prop = y[..., 2] / n
        mass = n.sum((1, 2)) / n.sum()
        signs = np.array([1, -1] * 12)
        w = mass[:, None, None] * np.repeat(weights, 2, axis=0) * signs[:, None]
        score = (w * prop).sum()
        uncertainty = ((w * w) / n).sum()
        k = 7.5 * (score - sqrt(uncertainty * log(300) / 2) - 1e-12)
        label = log(3) - 1.283 * (1 - k)
        row = expected["samples"][key]
        for field, value in (
            ("D", score),
            ("V", uncertainty),
            ("K_lower", k),
            ("log_dimension_lower", label),
        ):
            lower, upper = row[field]
            assert lower < value * 1e9 < upper


def native():
    charts, words = electric_audit.operator_state_tables()
    chart = charts[30]
    u = chart.conj().T @ words[1:25:2] @ chart
    vec = ((u[:, :3, :3] - np.eye(3)) / (np.exp(1j * np.pi / 6) - 1)).reshape(12, 9)
    phi = np.eye(3).ravel() / sqrt(3)
    identity = np.eye(9)
    p = np.outer(phi, phi)
    swap = identity.reshape((3, 3, 3, 3)).transpose(1, 0, 2, 3).reshape(9, 9)
    k = 1.5 * (p - vec.T @ vec.conj() / 12)
    sym = (identity + swap) / 2
    np.testing.assert_allclose(k, p - (sym - p) / 20 - (identity - sym) / 4, atol=1e-12)
    return k, p


def test_unrestricted_cancellation():
    # Order A,R,B. Q puts A and a conjugate B in the singlet.
    k, p = native()
    effect = np.kron(k, np.eye(3))
    singlet = (
        np.kron(p, np.eye(3))
        .reshape((3,) * 6)
        .transpose(0, 2, 1, 3, 5, 4)
        .reshape(27, 27)
    )
    unit = np.eye(27)
    cost = log(8) * (unit - singlet)

    def witness(slope):
        return cost - log(3) * unit + slope * (unit - effect)

    critical = brentq(
        lambda slope: np.linalg.eigvalsh(witness(slope)).min(), 1.28, 1.29
    )
    assert 1.2829845117 < critical < 1.2829845118
    assert np.linalg.eigvalsh(witness(1.283)).min() > 9e-6
    # Singlet on the inside cancels all colour. Its AR statistic is zero.
    assert abs(np.trace(singlet @ effect)) < 1e-12
    assert abs(np.trace(singlet @ cost)) < 1e-12
    # A correlated adversary can meet the exact straight line.
    ev, v = np.linalg.eigh(witness(critical))
    assert max(abs(ev[:3])) < 1e-10 and ev[3] > 0
    psi = v[:, 0]
    rho = np.outer(psi, psi.conj())
    val = np.trace(rho @ effect).real
    assert abs(val - 0.36540757384) < 1e-9
    assert abs(np.trace(rho @ cost) - log(3) + critical * (1 - val)) < 1e-10
    assert np.trace(p @ k).real > 1 - 1e-13


def test_rational_log_bounds_and_matched_comparison():
    def partial(x):
        return sum(2 * x ** (2 * j + 1) / (2 * j + 1) for j in range(15))

    assert partial(Q(1, 2)) > Q("1.098612")
    assert 3 * partial(Q(1, 3)) > Q("2.079441")
    selected = json.loads((r.HERE.parent / "record.json").read_bytes())
    lower = Q(selected["lower_limits"]["unconditioned_overlap"][0], 10**9)
    # The saved number bounds the measured statistic itself.
    assert selected["signed_score"][0] == 82983670
    assert r.pair.record() == selected
    p = Q(selected["colour"][1], 10**9)
    assert (Q("1.098612") - Q("1.283")) * p + Q("1.283") * lower > Q("0.52950")
