"""An independent count, shutter and sign check using only the saved pilots."""

import json
from fractions import Fraction as Q
from itertools import permutations
from math import prod
from pathlib import Path

import numpy as np

ROOT = Path(__file__).parent
DATA = json.loads((ROOT / "readings.json").read_bytes())
ECHO = json.loads((ROOT.parents[5] / "row_27/phase_source/stationary/revisit/readings.json").read_bytes())
PILOTS = {int(t): np.array([[Q(x) for x in row] for row in a])
          for t, a in DATA["pilots"].items()}


def det(a):
    n = len(a)
    return sum(
        (-1) ** sum(p[i] > p[j] for i in range(n) for j in range(i + 1, n))
        * prod(a[i, p[i]] for i in range(n))
        for p in permutations(range(n))
    )


def test_exact_signs():
    # Congruence by a circulant blank avoids computing its inverse.
    # All three uncalibrated matrices commute with the symmetric blank.
    for t in (18, 24):
        D = PILOTS[t][:, 5:]
        a = PILOTS[t - 8][:, :5]
        b = PILOTS[t - 16][:, :5]
        u = PILOTS[8][:, :5]
        v = PILOTS[16][:, :5]
        P = a @ u.T / 180
        H = b @ (2 * u - v).T / 360
        B = b @ (u - v).T / 5
        assert det(D) != 0
        for M in (P, H, B):
            np.testing.assert_array_equal(D @ M, M @ D)
        for c in (Q(-4, 9), Q(4, 9)):
            blank = D + c * B
            checks = [D.T @ blank]
            if t == 18:
                checks.append(-blank.T @ H)
            else:
                checks.extend([blank.T @ H, blank.T @ (14 * H - 15 * P)])
            for M in checks:
                assert all(det((M + M.T)[:k, :k]) > 0 for k in range(1, 6))


def test_shutter_and_common_current():
    # Count and normalized power on the blank. Switch off each axis in turn.
    for t in (18, 24):
        D = PILOTS[t][:, 5:].astype(float)
        for i in (None, *range(5)):
            X = D.copy()
            n = 5
            if i is not None:
                X[:, i] = 0
                n = 4
            M = np.linalg.solve(D, X)
            assert np.linalg.matrix_rank(M) == n
            assert abs(np.square(M).sum() - n) < 1e-14
        for e in range(5):
            rays = np.column_stack([PILOTS[t - k][:, e] for k in (8, 16)]).astype(float)
            fixed = np.eye(5) - rays @ np.linalg.pinv(rays)
            assert np.linalg.matrix_rank(fixed @ D, tol=1e-12) == 3
            assert abs(fixed @ rays).max() < 1e-14
            # The first two emission channels could carry arbitrary currents.
            assert abs(fixed @ (D + rays @ D[:2]) - fixed @ D).max() < 1e-14


def test_binned_ports_and_power():
    assert DATA["faces"][:2] == ECHO["receiver"]
    c = DATA["coefficient"]
    r = np.exp(-ECHO["loss"])
    for t in (18, 24):
        a = PILOTS[t - 8][:, :5].astype(float)
        b = PILOTS[t - 16][:, :5].astype(float)
        u = PILOTS[8][:, :5].astype(float)
        v = PILOTS[16][:, :5].astype(float)
        D = PILOTS[t][:, 5:].astype(float)
        bins = np.array(ECHO["records"]["(8, 16)"]["weak"]["bins"]) / ECHO["scale"]
        for i, name in enumerate(ECHO["order"][1:], 1):
            x = np.array(ECHO["edge_x"][i])
            out = []
            for step in (-1, 1):
                T = D.copy()
                for e in range(5):
                    first = np.zeros(5)
                    last = c * (u[:, e] - v[:, e])
                    for q, y in zip((1, 4), x, strict=True):
                        amp = step * q**2 * y / 18
                        first += amp * u[:, e] / 2
                        last += amp * ((1 + r**(q**2)) * v[:, e] / 4
                                      - (1 + r**(q**2)) * u[:, e] / 2)
                    diff = np.outer(a[:, e], first) + np.outer(b[:, e], last)
                    if e == 0 and step == 1:
                        assert abs((D + diff)[:2, 0] - bins[i, :, t]).max() < 3e-13
                    T += diff / 5
                out.append(np.linalg.solve(D, T))
            # Exact central difference of a quadratic at the reference.
            S = (out[1].T @ out[1] - out[0].T @ out[0]) / 2
            old = DATA["results"][str(t)]["readings"][name]
            np.testing.assert_allclose(np.linalg.eigvalsh(S), old["modes"], atol=2e-14, rtol=0)
            assert abs(np.trace(S) - old["total"]) < 2e-14
