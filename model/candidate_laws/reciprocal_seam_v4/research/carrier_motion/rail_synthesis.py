"""Three distinct spherical interpretations of six ordered Level 202 lags."""

import json
from fractions import Fraction as F
from functools import lru_cache

import numpy as np
import sympy as sy
from flint import fmpq, fmpq_mat
from mpmath import mp

from .rail_isotropy import returns
from .rail_layers import X, powers
from .rail_live import HERE, digest, read
from .rail_vacuum import geometry

# R=16, Delta=1, dx=2. Each entry is (w=m/R, q=H^2 R^2, sqrt(F_R)).
CHOICES = {
    "flat": (F(0), F(0), F(1)),
    "de_sitter": (F(0), F(9, 25), F(4, 5)),
    "exterior": (F(31, 800), F(9, 25), F(3, 4)),
}


def rational(x):
    return np.vectorize(F, otypes=[object])(x)


def blocks():
    _, K = returns()
    vals = powers([sy.zeros(9), *K])
    modes = []
    for n in range(13):
        poly = sy.Poly(sy.chebyshevt(n, 3 * X - 2), X)
        m = sum((poly.nth(i) * vals[i] for i in range(n + 1)), sy.zeros(9))
        modes.append(rational(np.asarray(m)))
    return np.array(
        [
            np.block(
                [
                    [
                        sum(
                            modes[abs(k + i * a + j * b)]
                            for a in (-1, 1)
                            for b in (-1, 1)
                        )
                        / 4
                        for j in range(4)
                    ]
                    for i in range(4)
                ]
            )
            for k in range(7)
        ]
    )


def residual(G, x, Y):
    k = G @ x
    n, h = x.shape
    i, j = np.triu_indices(h)
    jac = np.zeros((len(G), len(i), n, h), dtype=x.dtype)
    jac[:, np.arange(len(i)), :, i] = k[:, :, j].transpose(2, 0, 1)
    jac[:, np.arange(len(i)), :, j] += k[:, :, i].transpose(2, 0, 1)
    return ((x.T @ k - Y)[:, i, j].ravel(), jac.reshape(-1, x.size))


@lru_cache(maxsize=3)
def primitive(q, f):
    # F(R(1-y))=f^2(1+P(y))/(1-y). Integrate (1-y) sum_{k=0}^43 (-P)^k.
    a = [0, (1 - 3 * q) / f**2, 3 * q / f**2, -q / f**2]
    assert sum(abs(v) / 4**i for i, v in enumerate(a)) < F(1, 5)
    v = [F(1)]
    result = [F()] * (3 * 43 + 3)
    for _ in range(44):
        for i, t in enumerate(v):
            result[i + 1] += t / (i + 1)
            result[i + 2] -= t / (i + 2)
        v = np.convolve(v, a).tolist()
    return result


def distance(y, q, f):
    assert 0 <= y <= F(1, 4)
    ans = F()
    for v in reversed(primitive(q, f)):
        ans = y * ans + v
    return 16 * ans / f


def location(w, q, f):
    if not q:
        assert not w
        return [F(0), F(1, 8), F(1, 4)]
    with mp.workdps(65):
        r, _ = geometry(
            mp.mpf(16),
            mp.mpf(16) * w.numerator / w.denominator,
            mp.mpf(q.numerator) / (256 * q.denominator),
            mp.mpf(2),
            3,
        )
        pts = [F(int(mp.nint((1 - t / 16) * 10**24)), 10**24) for t in r]
    assert pts[0] == 0
    err = F(1, 10**24)
    tail = 4 / f * F(1, 5) ** 44 * F(5, 4)
    for j, x in enumerate(pts[1:], 1):
        assert distance(x - err, q, f) + tail < 2 * j < distance(x + err, q, f) - tail
    return pts


def target(name):
    w, q, f = CHOICES[name]
    assert f**2 == 1 - 2 * w - q
    y = location(w, q, f)

    def moment(l):
        diag = []
        for t in y:
            a = w / (1 - t)
            u = (1 - 2 * a - q * (1 - t) ** 2) / (16 * f * (1 - t)) ** 2
            diag.append(F(1, 4) - F(3, 2) * u * (2 * a + l * (l + 1)))
        # Visits through degree six touch the fourth shell by a round trip only.
        J = np.diag(diag + [F(1, 4)]) + F(3, 8) * (
            np.eye(4, k=1, dtype=int) + np.eye(4, k=-1, dtype=int)
        )
        I = np.eye(4, dtype=int)
        u, v = I, J
        z = [F(1)]
        for _ in range(6):
            z.append(v[0, 0])
            u, v = v, 2 * J @ v - u
        return z

    return np.array(
        [np.diag([a, b, b, b]) for a, b in zip(moment(0), moment(1), strict=True)]
    )


def norm(a):
    return max(sum(map(abs, row)) for row in a)


def matrix(a):
    return fmpq_mat(
        [[fmpq(int(t.numerator), int(t.denominator)) for t in row] for row in a]
    )


def approximate_inverse(J):
    return rational(np.linalg.pinv(J.astype(float)))


def refine(G, x, Y):
    """Optional search step. Verification uses the stored rational centres."""
    x = rational(x)
    A = approximate_inverse(residual(G, x, Y)[1])

    def fixed(t):
        return F(round(t * 10**32), 10**32)

    for _ in range(3):
        r, _ = residual(G, x, Y)
        x = np.vectorize(fixed, otypes=[object])(x - (A @ r).reshape(x.shape))
    return x


def certificate(G, x, Y):
    r, J = residual(G[:6], x, Y[:6])
    A = approximate_inverse(J)
    assert norm(A) < 1700
    assert max(map(abs, x.ravel())) < 27
    assert max(map(abs, r)) < F(1, 10**23)
    R = (matrix(J) * matrix(A) - fmpq_mat(np.eye(60, dtype=int).tolist())).tolist()
    assert norm(R) < fmpq(1, 10**6)
    assert max(sum(map(abs, t.ravel())) for t in G) < 1800
    rho = F(1, 10**15)
    assert F(2, 10**18) + rho * F(1, 10**6) + 1800 * (1700 * rho) ** 2 < rho
    assert F(1, 10**6) + 2 * 1800 * 1700**2 * rho < F(1, 1000)
    err = 1800 * 1700 * rho * (54 + 1700 * rho) + F(1, 10**18)
    tail = (x.T @ G[6] @ x - Y[6])[0, 0]
    assert tail + err < F(-17, 1000)
    return {
        "coefficient_radius": "17/10000000000000",
        "sixth_chebyshev_monopole_residual_ceiling": str(F(-17, 1000)),
        "sixth_chebyshev_monopole_residual_near": round(float(tail), 9),
    }


def make():
    G = blocks()
    weights = read("rail_synthesis_weights")
    results = {}
    for name, (w, q, f) in CHOICES.items():
        x = rational(np.asarray(weights[name], dtype=object))
        Y = target(name)
        results[name] = {
            "mass_over_R": str(w),
            "H2_R2": str(q),
            "screen_F": str(f * f),
            "shell_offsets_as_fractions_of_R": list(map(str, location(w, q, f))),
            "certificate": certificate(G, x, Y),
        }
    return {
        "scope": "2a to 2b. Supplied reciprocal filters matching chosen static spherical potentials on the same calibrated Level 202 lag matrices. Existence of a finite description. No selection, common clock or source-dependent geometry inferred.",
        "source": read("rail_isotropy")["source"],
        "inputs": {
            f: digest(HERE / f)
            for f in (
                "rail_synthesis_weights.json",
                "rail_isotropy.json",
                "rail_vacuum.json",
            )
        },
        "orders": "Rows are the nine active columns within each Chebyshev degree 0 through 3, applied to Y=3X-2. Columns are one monopole and three dipoles.",
        "screen_radius_in_clock_steps": 16,
        "optical_spacing": 2,
        "matched_lags": 6,
        "withheld_lag": 7,
        "withheld_monopole_error_below": "-17/364500",
        "fits": results,
    }


if __name__ == "__main__":
    print(json.dumps(make(), indent=2))
