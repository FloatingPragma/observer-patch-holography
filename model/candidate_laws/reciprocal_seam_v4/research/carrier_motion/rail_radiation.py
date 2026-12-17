"""A compact scalar realization of the finite ordered table, in flat and static de Sitter optical charts."""

import json
from math import comb, factorial

import numpy as np
import sympy as sy

from .rail_caps import ACTIVE, HERE, HORIZON, Cut, decode, digest, encode, read
from .rail_harmonic import atlas, inv, simplify

BLOCKS = [slice(0, 1), slice(1, 4), slice(4, 9)]
DEGREE = 12
WIDTH = sy.Rational(1, 4)
CHARTS = {"flat": sy.S.Zero, "static_L3": sy.Rational(1, 9)}


def gram_blocks(H, M):
    """Integrals over dOmega/(4 pi). L and W stand for the coefficients in the harmonic basis."""
    L, W = inv(M), simplify(inv(H) * M.T)
    blocks = []
    for j in BLOCKS:
        G = H[j, j]
        x, y = L[j, :], W[j, :]
        blocks.append(tuple(simplify(u.T * G * v) for u, v in ((x, x), (y, y), (y, x))))
    assert sum((b[2] for b in blocks), sy.zeros(9)) == sy.eye(9)
    return blocks


def profile(h, width=WIDTH):
    """Exact radial integrals for a C11 pulse, h=1/L^2, unit visit spacing."""
    u = sy.Symbol("u")
    f = sy.Poly((1 - u**2) ** DEGREE, u)
    norms = []
    for j in range(1, 5):
        f = f.diff()
        val = sum(
            2 * sy.Rational(c, k + 1) for (k,), c in (f * f).terms() if k % 2 == 0
        )
        norms.append(val * width ** (1 - 2 * j))
    a, b, c, d = norms
    scale = [a, b + h * a, c + 5 * h * b + 4 * h * h * a]
    dual = [b, c + h * b, d + 5 * h * c + 4 * h * h * b]
    return [(2 * x, y / (4 * x * x)) for x, y in zip(scale, dual, strict=True)]


def derivative(x, n):
    """Evaluate the polynomial in factored form, including the zero exterior."""
    z = x / float(WIDTH)
    a, b = np.maximum(1 - z, 0), np.maximum(1 + z, 0)

    def falling(k):
        return factorial(DEGREE) // factorial(DEGREE - k)

    return (
        sum(
            (-1) ** j
            * comb(n, j)
            * falling(j)
            * falling(n - j)
            * a ** (DEGREE - j)
            * b ** (DEGREE - n + j)
            for j in range(n + 1)
        )
        / float(WIDTH) ** n
    )


def lifted(x, h, centre, degree, is_dual, normalization):
    """Reduced Cauchy values and velocities at t=0, calculated before radial integration."""
    curvature = np.sqrt(float(h))
    C = curvature / np.tanh(curvature * x) if h else 1 / x

    def evaluate(t):
        def pair(n):
            d = t + n + int(is_dual)
            return derivative(-x - centre, d) - (-1) ** n * derivative(x - centre, d)

        value = pair(0)
        if degree == 1:
            value = pair(1) + C * value
        if degree == 2:
            value = pair(2) + 3 * C * pair(1) + (3 * C * C - float(h)) * value
        return value / float(normalization) if is_dual else value

    return evaluate(0), evaluate(1)


def radial_check(h, norms, order=96):
    """Check unit dual/primary pairings on full radial shells, including opposite null centres."""
    z, w = np.polynomial.legendre.leggauss(order)
    err = 0.0
    for j, (m, _) in enumerate(norms):
        for radius in (0.5, 1.5, 2.5, 3.5):
            x = radius + float(WIDTH) * z
            for sign in (-1, 1):
                a, b = lifted(x, h, radius * sign, j, True, m)
                for other in (-1, 1):
                    c, d = lifted(x, h, radius * other, j, False, m)
                    val = float(WIDTH) * float(w @ (a * d - b * c))
                    err = max(err, abs(val - int(sign == other)))
    assert err < 2.0e-11
    return err


def apparatus():
    cap = read("rail_caps")
    idx = list(ACTIVE)
    full = [decode(z) for z in cap["responses"]]
    lags = [r[idx, idx] for r in full]
    P = decode(cap["static_projection"])
    c = Cut()
    assert c.meta["manifest_sha256"] == cap["source"]["manifest_sha256"]
    _, (_Y, H, M, L, W) = atlas(c, "P", cap, read("rail_pool"))
    saved = read("rail_harmonic")
    assert encode(L) == saved["early"] and encode(W) == saved["late_dual"]
    return cap, full, lags, P, gram_blocks(H, M)


def synthesize(blocks, lags, n):
    """Null centres are indexed from 0 to 7. Translate the second smear by n."""
    value = sy.zeros(9)
    for _, _, pair in blocks:
        for i, ki in enumerate(lags[1:], 1):
            if i == n:
                value += ki * pair
            if i == -n:
                value -= pair.T * ki.T
    return simplify(value)


def make():
    cap, full, lags, P, blocks = apparatus()
    assert len(lags) == HORIZON + 1
    results = {}
    for name, h in CHARTS.items():
        values = profile(h)
        residual = radial_check(h, values)
        results[name] = {
            "inverse_radius_squared": str(h),
            "dual_normalization_and_dual_energy": [list(map(str, p)) for p in values],
            "numerical_shell_check": "max absolute error < 2e-11"
            if residual < 2.0e-11
            else "failed",
        }
    for n in range(-HORIZON, HORIZON + 1):
        predicted = P.T * synthesize(blocks, lags, n) * P
        assert predicted == (full[n] if n >= 0 else -full[-n].T)
    assert synthesize(blocks, lags, HORIZON + 1).is_zero_matrix
    assert all(x != 0 for x in full[-1].diagonal())
    return {
        "scope": "2a to 2b. Finite CCR on fixed central labels. The scalar filters, spacing and optical charts are supplied. No vacuum, physical support or time calibration selected.",
        "source": cap["source"],
        "inputs": {
            f: digest(HERE / f)
            for f in ("rail_caps.json", "rail_harmonic.json", "rail_pool.json")
        },
        "charts": results,
        "pulse_exponent": DEGREE,
        "pulse_half_width": str(WIDTH),
        "support_outer_radius": str(sy.Rational(HORIZON, 2) + WIDTH),
        "infimum_radius": str(sy.Rational(HORIZON, 2)),
        "positive_lag_entries_each": cap["entries"],
        "ordered_variables": cap["ordered_variables"],
        "lag_8_of_this_realization": "zero by separated support",
        "lag_7_diagonal": list(map(str, full[-1].diagonal())),
    }


if __name__ == "__main__":
    print(json.dumps(make(), indent=2))
