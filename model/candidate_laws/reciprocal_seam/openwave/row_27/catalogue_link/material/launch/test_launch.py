"""Recompute the finite joint probability and current using the four-unit writes."""

from math import pi

import numpy as np
from sympy import symbols, simplify, sqrt, diff
from scipy.linalg import expm

from model.candidate_laws.reciprocal_seam.openwave.row_27.catalogue_link.material.launch import (
    read as r,
)


def test_enclosures():
    assert r.r.m.matches(r.HERE / "readings.json", r.run())
    x = symbols("x", positive=True)
    f = sqrt(x / (1 - x / 36))
    assert (
        simplify(diff(f, x, 3) / f - 108 * ((x - 9) ** 2 + 81) / (x**3 * (36 - x) ** 3))
        == 0
    )


def test_shift_from_unconditioned_exit_populations():
    d, p, C, f, g, ls, arms = list(r.r.panels())[1]
    source = [3 * int([a[0], a[3]] == d["formed"]) for a in p["taps"]]
    # This compression gives one algebraic spectral control, not a completion.
    # The physical enclosures use all admissible completions instead.
    op = (C * (6 / np.array(p["corners"]))) @ C.T
    ev, Q = np.linalg.eigh(op)
    sigma = np.sqrt(np.where(ev > 1e-12, ev, 0) / (1 - ev / 36))
    V = 9 * (Q * sigma) @ Q.T
    s2 = -(np.eye(len(op)) - op / 3 + op @ op / 81) @ source
    pilot = (np.eye(len(op)) - op / 9) @ arms[1]
    H = np.diag([3, 1, 1, 1]) / 2
    H[0, 1:] = H[1:, 0] = -0.5
    writes = np.vstack([np.zeros(3), 4 * np.eye(3)])
    for case in r.run()["cases"]:
        edges = []
        for tap in case["contacts"]:
            (j,) = [i for i, x in enumerate(p["taps"]) if x[:6] == tap]
            edges.append((j, 1 if tap[0] == case["owners"][0] else -1))
        B = np.array([k * np.eye(len(C))[i] for i, k in edges])
        np.testing.assert_allclose(B @ s2, [1 / 513, -1 / 513, 0], atol=1e-15)
        np.testing.assert_allclose(B @ pilot, [1 / 19, -1 / 19, 0], atol=1e-15)
        t = writes @ B
        z = t[:, None, :] - t[None, :, :]
        factors = np.exp(-np.einsum("ija,ab,ijb->ij", z, V, z) / (2 * 54**2))
        for cert in case["visibility"]:
            val = factors[tuple(cert["pair"])]
            assert cert["visibility"][0] <= val <= cert["visibility"][1]
        for key, time in (("ordinary", 2), ("alias", 2 + 2 * pi)):
            U = expm(-1j * time * H)

            def bank(source, pilot_sign):
                e = -1 + B @ (pilot_sign * pilot - source * s2)
                phase = np.exp(-1j * np.sum((e + writes) ** 2, axis=1) / 108)
                state = U[:, 0] * phase
                R = np.outer(state, state.conj()) * factors
                out = U @ R @ U.conj().T
                assert abs(np.trace(out) - 1) < 1e-12
                assert abs(np.trace(H @ out) - np.trace(H @ R)) < 1e-12
                return np.r_[out.diagonal().real, np.trace(H @ out).real]

            def difference(sign):
                return (bank(1, sign) - bank(0, sign)) / 2

            c, x, y, z0, w = difference(0)
            impact = 2 * (difference(1) - difference(-1))
            est = dict(
                parked_range=np.dot(case["hops"], bank(0, 0)[:4]),
                strict_range=np.dot(case["hops"], (bank(1, 0) + bank(0, 0))[:4] / 2),
                centre=c,
                x=x,
                y=y,
                silent=z0,
                exchange=w,
                signed=x - y,
                hops=np.dot(case["hops"], [c, x, y, z0]),
                pilot_write=impact[1] - impact[2],
            )
            for name, value in est.items():
                lo, hi = case[key][name]
                assert lo <= value <= hi, (name, lo, value, hi)
