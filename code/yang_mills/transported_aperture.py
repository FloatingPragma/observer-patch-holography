"""Reproducible finite checks of Sections 26–27.

The rotation calculation isolates the tangent term. The separate square
calculation uses the full invariant Hilbert space of one open SU(2) face.
Neither calculation samples or fits the periodic vacuum.
"""

import json
from decimal import Decimal, localcontext
from fractions import Fraction as F
from math import isqrt


def contrast(d):
    """Rational bounds at the Gaussian end of the tuning interval."""
    if d < 3:
        raise ValueError("Simple Lie algebra required")
    delta = F(d, 8 * 10**13) * F(4, 5) ** (d - 8)
    diff = F(140**2 - 61**2 - 49**2, 1000**2)
    lower = d * diff / (200 * 16000**2 * F(5, 4) ** (d + 2))
    if lower <= 2 * delta:
        raise ArithmeticError("Insufficient tuning margin")
    return {
        "target": delta,
        "endpoint_lower_over_target": lower / delta,
        "smoothed_home_difference_lower": 3 * delta / 8,
        "smoothed_home_lag_two_lower": 9 * delta**2 / 16,
    }


def column_variance(n, g):
    """n² independent columns, n shared rotations and n samples per column.

    Uniform unit-ball generators in R³, SU(2) fundamental representation.
    The tangent offset from the adjacent face cancels exactly at zero angle.
    """
    if n < 1 or not 0 <= g <= 1:
        raise ValueError("Require n positive, 0 <= g <= 1")
    g = F(g)
    # Adjoint rotation mean (1-q) I. Bound q by alternating cosine.
    hi = g**2 / 5
    lo = hi - g**4 / 84
    # First two Bonferroni terms for 1-(1-q)^n.
    return (
        F(2 * n, 5) * max(lo, n * lo - n * (n - 1) * lo**2 / 2),
        F(2 * n, 5) * min(1, n * hi),
    )


def axis_residues(length, symmetry=4):
    """Incoming degree residues backwards from the deleted edge.

    The source has divergence one. At the intervening vertices divergence
    vanishes. All outward transverse contributions at a vertex agree modulo
    the symmetry sum, so their total is zero modulo the orbit size.
    """
    if length < 2 or symmetry < 1:
        raise ValueError("Missing complementary path or invalid symmetry")
    outgoing = 0
    result = []
    for j in range(length - 1):
        outgoing = (outgoing - int(j == 0)) % symmetry
        result.append(outgoing)
    return result


def _trial(k, count):
    """Approximate inverse iteration. No Decimal calculation is trusted."""
    with localcontext() as ctx:
        ctx.prec = 58
        c = Decimal(2 * k**2)
        diagonal = [2 * c + Decimal(j * (j + 2)) / c for j in range(count)]
        # Shift below the first eigenvalue for the reported k.
        pivot = []
        for a in diagonal:
            pivot.append(a - Decimal("2.8") - (c**2 / pivot[-1] if pivot else 0))
        vector = [Decimal(1)] * count
        for _ in range(25):
            for j in range(1, count):
                vector[j] += c * vector[j - 1] / pivot[j - 1]
            vector[-1] /= pivot[-1]
            for j in reversed(range(count - 1)):
                vector[j] = (vector[j] + c * vector[j + 1]) / pivot[j]
            scale = max(map(abs, vector))
            vector = [v / scale for v in vector]
        return [round(x * 10**44) for x in vector]


def _negative_count(k, count):
    """Sturm count below five for the form-lowered finite block.

    Scale K by c=2 k². Delete the edge to the tail and subtract c²
    at both boundary vertices. The remaining tail magnetic form is
    nonnegative by diagonal dominance.
    """
    c = 2 * k**2
    if count * (count + 2) <= 5 * c:
        raise ArithmeticError("Electric lower bound does not clear five")
    older, old = 0, 1
    changes = 0
    for j in range(count):
        diagonal = j * (j + 2) + 2 * c**2 - 5 * c
        if j == count - 1:
            diagonal -= c**2
        new = diagonal * old - c**4 * older
        if not new:
            raise ArithmeticError("Zero Sturm pivot")
        changes += int((old > 0) != (new > 0))
        older, old = old, new
    return changes


def _enclose(center, error, units=10**8):
    low = (center - error) * units
    high = (center + error) * units
    return [low // 1, -((-high) // 1)]


def square(k, count=None):
    """Certify full-space V, V² and 2V-|b|² on one SU(2) square, g=1/k."""
    if not isinstance(k, int) or k < 2:
        raise ValueError("Integer inverse coupling >= 2 required")
    if count is None:
        count = 16 * k
    if _negative_count(k, count) != 1:
        raise ArithmeticError("Ground level is not isolated by this bound")
    c = 2 * k**2
    # Extra slot retains the leakage -c v_last. Two zeros allow both neighbours.
    v = _trial(k, count) + [0, 0]
    mag = [c * (2 * v[j] - v[j - 1] - v[j + 1]) for j in range(count + 1)]
    scaled = [c * w + j * (j + 2) * v[j] for j, w in enumerate(mag)]
    norm = sum(x**2 for x in v)
    energy = F(sum(x * y for x, y in zip(v, scaled)), c * norm)
    residual_sq = F(sum(x**2 for x in scaled), c**2 * norm) - energy**2
    if energy >= 5 or residual_sq < 0:
        raise ArithmeticError("Residual or energy check failed")
    precision = 10**50
    residual = F(1 + isqrt(int(residual_sq * precision**2)), precision)
    # After phase alignment the distance is <= sqrt(2) r/(5-E).
    if residual >= 5 - energy:
        raise ArithmeticError("Residual could belong to an excited level")
    distance = 2 * residual / (5 - energy)
    first = F(sum(x * y for x, y in zip(v, mag)), norm)
    second = F(sum(x**2 for x in mag), norm)
    err1 = 2 * (4 * c) * distance
    err2 = 2 * (4 * c) ** 2 * distance
    return {
        "inverse_g": k,
        "trial_dimension": count,
        "second_energy_lower": 5,
        "ground": _enclose(energy, residual),
        "V": _enclose(first, err1),
        "V_squared": _enclose(second, err2),
        "twice_V_minus_b_squared": _enclose(second / (4 * k**2), err2 / (4 * k**2)),
    }


def report():
    return {
        "dimensions": {str(d): contrast(d) for d in (3, 8, 14, 248)},
        "tangent_model": {
            "description": "Uniform SU(2) balls, matched adjacent offset. Not vacuum data.",
            "commuting_control": 0,
            "variance": [
                {
                    "n": t**4,
                    "g=n^(-3/4)": column_variance(t**4, F(1, t**3)),
                    "g=n^(-1)": column_variance(t**4, F(1, t**4)),
                    "g=n^(-5/4)": column_variance(t**4, F(1, t**5)),
                }
                for t in (2, 4, 8, 16)
            ],
        },
        "axis_mod_four": axis_residues(8),
        "axis_without_rotation": axis_residues(8, 1),
        "open_square": {
            "domain": "Full SU(2) class functions on one open square. Interval endpoints in 1e-8.",
            "readings": [square(k) for k in (2, 4, 8, 16)],
        },
        "periodic_continuum_gap_claim": False,
    }


if __name__ == "__main__":
    print(json.dumps(report(), indent=2, default=str))
