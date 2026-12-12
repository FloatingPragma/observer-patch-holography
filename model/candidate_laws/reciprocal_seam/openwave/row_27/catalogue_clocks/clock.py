"""Finite observer comparisons with the receiver origins removed."""

from fractions import Fraction as Q
from hashlib import sha256

import sympy as sy


def require(claim, message):
    if not claim:
        raise ValueError(message)


NEAR = (0, -2, 0, 1)
FAR = (1, 2, -4, 0, 1)


def stencil(coeff):
    t = sy.Symbol("t")
    u = 12 - 9 * (t + t**-1)
    q = sum(c * u**i for i, c in enumerate(coeff))
    return list(map(int, sy.Poly((q * t ** (len(coeff) - 1)).expand(), t).all_coeffs()))


def transform(x, coeff):
    """For integer input x[t]=9**(t+1) times an increment. No temporal wrap."""
    out = [0] * len(x)
    for c in reversed(coeff):
        step = (
            [0]
            + [
                12 * v - 81 * out[i - 1] - out[i + 1]
                for i, v in enumerate(out[1:-1], 1)
            ]
            + [0]
        )
        out = [s + c * v for s, v in zip(step, x, strict=True)]
    return out[4:-4]


def certify(C):
    g = C.T * C
    h = g - 6 * sy.eye(g.rows)
    n, f = C[51, :], C[1, :]
    rows = []
    for k in range(5):
        rows.extend([n, f])
        n, f = n * h, f * h
    block = sy.Matrix.vstack(*rows)
    rel = sy.Matrix([v for a, b in zip(NEAR + (0,), FAR, strict=True) for v in (a, -b)])
    require(
        rel.T * block == sy.zeros(1, 27) and block.rank() == 9, "Nonminimal relation"
    )
    require(
        C[53, :] == C[1, :]
        and C[105, :] == -C[51, :]
        and C[52, :] == -C[1, :] - C[51, :],
        "Different shared port",
    )
    return g


def words(signs, n):
    return [signs[i : i + n] for i in range(len(signs) + 1 - n)]


def timestamps(signs, n, scale=1, offset=0):
    return [(key, j * scale + offset) for j, key in enumerate(words(signs, n))]


def align(a, b):
    """Input two local lists of labelled sightings. No opening indices or tick headers."""
    left = dict(a)
    right = dict(b)
    require(len(a) == len(left) and len(b) == len(right), "Repeated sighting")
    points = [(t, right[key]) for key, t in a if key in right]
    require(len(points) >= 3, "Insufficient shared sightings")
    (x, y), (p, q) = points[:2]
    rate = Q(q - y, p - x)
    off = y - rate * x
    missed = sum(rate * i + off != j for i, j in points[2:])
    return dict(
        first_two=points[:2],
        rate=str(rate),
        offset=str(off),
        held=len(points) - 2,
        missed=missed,
    )


def synchronize(n, f):
    x = transform(n, NEAR)
    y = transform(f, FAR)
    require(x == y and len(x) == 2992, "Different observations")

    def sign(seq):
        return "".join("1" if v > 0 else "0" for v in seq)

    require(
        all(abs(v) * 10000 > 2 * 9**t for t, v in enumerate(x, 5)), "Unresolved minimum"
    )
    lo = min(abs(v) / 9**t for t, v in enumerate(x, 5))
    pn, pf = stencil(NEAR), stencil(FAR)
    require(
        Q(2, 10000) > max(sum(map(abs, c)) for c in (pn, pf)) * Q(1, 5_000_000_000),
        "Unresolved sign",
    )
    u, v = sign(x), sign(y)
    keys = words(u, 100)
    prev = words(u, 99)
    require(
        len(set(keys)) == len(keys) and len(set(prev)) < len(prev),
        "Unexpected recurrence",
    )
    a, b = u[137:2689], v[389:]
    near, far = timestamps(a, 100), timestamps(b, 100)
    fit = align(near, far)
    calibration = align(timestamps(a, 100, 7, 3), timestamps(b, 100, 5, -100))
    jump = align(near, [(key, j + int(j >= 1000)) for key, j in far])
    require(
        fit["rate"] == "1"
        and fit["offset"] == "-252"
        and fit["missed"] == 0
        and calibration["rate"] == "5/7"
        and calibration["missed"] == 0
        and jump["missed"] > 0,
        "Clock discrimination",
    )
    return dict(
        near=pn,
        far=pf,
        centres=len(x),
        first_values=[str(Q(r, 9**t)) for t, r in enumerate(x[:5], 5)],
        min_modulus=round(float(lo), 12),
        signs_sha256=sha256(u.encode()).hexdigest(),
        unique_100=len(keys),
        unique_99=len(set(prev)),
        total_99=len(prev),
        hidden_starts=[137, 389],
        compare=fit,
        calibration=calibration,
        jump=jump,
    )


def monic(g):
    """Recurrence on archived scaled numerators from the calibrated circuit response."""
    q = g.charpoly().as_poly()
    x = q.gen
    p = q.exquo(sy.Poly((x - 6) * (x - 7), x))
    require(
        p.is_irreducible and p.degree() == 25 and max(abs(r) for r in g) < 18,
        "Changed spectrum",
    )
    # Largest eigenvalue is below 18 by the absolute row sum bound.
    require(
        max(sum(abs(k) for k in g.row(i)) for i in range(g.rows)) < 18,
        "Aliased second sighting",
    )
    h = sy.Poly(1, x)
    for i, c in enumerate(p.all_coeffs()[1:], 1):
        h = h * sy.Poly(x * x - 18 * x + 81, x) + sy.Poly(c * (-x) ** i, x)
    return list(map(int, h.all_coeffs()))


def certify_rank(data, coeff):
    """A nonzero modular Hankel determinant and a matching recurrence suffice."""
    d = len(coeff) - 1
    require(len(data) >= 2 * d, "Short record")
    prime = 1000000007
    h = [[data[i + j] % prime for j in range(d)] for i in range(d)]
    det = 1
    for j in range(d):
        i = next((i for i in range(j, d) if h[i][j]), None)
        require(i is not None, "Singular moment array")
        if i != j:
            h[j], h[i] = h[i], h[j]
            det = -det
        det = (det * h[j][j]) % prime
        inv = pow(h[j][j], -1, prime)
        for i in range(j + 1, d):
            m = h[i][j] * inv % prime
            for k in range(j + 1, d):
                h[i][k] = (h[i][k] - m * h[j][k]) % prime
    require(det % prime and coeff[0] == 1, "Singular moment array")
    require(
        all(
            sum(c * data[k - i] for i, c in enumerate(coeff)) == 0
            for k in range(d, len(data))
        ),
        "Recurrence mismatch",
    )
    return dict(order=d, determinant_mod_prime=det % prime, tested=len(data) - d)


def spectra(g, n, f):
    p = monic(g)
    # Interleaving two fixed slots gives a reflected copy of the spectrum.
    both = [0] * (2 * len(p) - 1)
    for i, u in enumerate(p):
        for j, v in enumerate(p):
            both[i + j] += u * v * (-1) ** j
    require(not any(both[1::2]), "Odd stride")
    changed = [
        x if i % 2 == 0 else y for i, (x, y) in enumerate(zip(n, f, strict=True))
    ]
    return dict(
        prime=1000000007,
        near=certify_rank(n[137:337], p),
        far=certify_rank(f[389:589], p),
        every_other_far=certify_rank(f[389:789:2], both[::2]),
        switching=certify_rank(changed[137:437], both),
        missed_by_fixed=sum(
            sum(c * changed[k - i] for i, c in enumerate(p)) != 0
            for k in range(187, 437)
        ),
    )
