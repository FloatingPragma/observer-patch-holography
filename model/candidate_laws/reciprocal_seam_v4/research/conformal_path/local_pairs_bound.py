"""Outward-rounded check of the withheld comparison, conditional on phase uncertainty."""

import json
from math import factorial
from pathlib import Path

import numpy as np
from flint import arb, ctx


def eye():
    return np.array([[arb(1), arb(0)], [arb(0), arb(1)]], dtype=object)


def coefficients(width, delay):
    m = 24 * width**2
    depth = 32 * width
    weights = [arb(1)]
    for j in range(1, depth + 1):
        weights.append(weights[-1] * (m + 1 - j) / (m + j))
    total = 2 * sum(weights) - 1
    # Fold the even response, integrate by parts twice, then distribute Q over f.
    c = [arb(0) for _ in range(depth + delay + 2)]
    for j in range(-depth, depth + 1):
        w = 9 * weights[abs(j)] / (2 * total)
        for n, factor in [(j + delay, 2), (j + delay - 1, -1), (j + delay + 1, -1)]:
            c[abs(n)] += factor * w
            c[max(abs(n) - 1, 0)] += factor * w
    return c


def response(data, c, err):
    if len(data) < len(c):
        raise ValueError("Truncated input")
    v = [
        sum(
            weight * arb(str(row[k]), err) for row, weight in zip(data, c, strict=False)
        )
        for k in range(len(data[0]))
    ]
    if len(v) == 3:
        a, b, h = v
        v = [a, (h - a - b) / 2, (h - a - b) / 2, b]
    return np.array(v, dtype=object).reshape(2, 2)


def det(m):
    return m[0, 0] * m[1, 1] - m[0, 1] * m[1, 0]


def positive(m):
    if not (det(m) > 0 and m[0, 0] > 0):
        raise ArithmeticError("Two directions unresolved")


def frame(h):
    positive(h)
    root = det(h).sqrt()
    return (eye() + (eye() * h.trace() - h) / root) / (h.trace() + 2 * root).sqrt()


def polar(m):
    a, b, c, d = m.flat
    if det(m) > 0:
        x, y = a + d, b - c
        out = [[x, y], [-y, x]]
    elif det(m) < 0:
        x, y = a - d, b + c
        out = [[x, y], [y, -x]]
    else:
        raise ArithmeticError("Frame parity unresolved")
    return np.array(out, dtype=object) / (x * x + y * y).sqrt()


def projector(h):
    r = (h + h.T) / 2 - eye() * (h.trace() / 2)
    norm = (r[0, 0] ** 2 + r[0, 1] ** 2).sqrt()
    if not norm > 0:
        raise ArithmeticError("Direction unresolved")
    return (eye() + r / norm) / 2


def inverse(target):
    def fn(z):
        return (-z).exp() * (1 + (1 - z) ** 2)

    def solve(p):
        a, b = arb(0), arb(16)
        if not fn(a) + fn(a / 4) > p > fn(b) + fn(b / 4):
            raise ArithmeticError("Distance beyond certified interval")
        for _ in range(80):
            m = (a + b) / 2
            y = fn(m) + fn(m / 4)
            if y > p:
                a = m
            elif y < p:
                b = m
            else:
                raise ArithmeticError("Unresolved distance")
        return a.union(b)

    return solve(target.lower()).union(solve(target.upper()))


def relation(a, b):
    z = inverse(sum(t * t for t in a.flat) + sum(t * t for t in b.flat))
    g = a * (z / 2).exp()
    h = b * (z / 8).exp()
    u = polar(4 * h - g)
    return u, projector((h - g) @ u.T) * z


def close_quad(links):
    ab, base = links["AB"]
    ac, c = links["AC"]
    ad, d = links["AD"]
    z = base.trace()
    if not z > 0:
        raise ArithmeticError("Anchors coincide")
    diff = c - d - ab @ (links["BC"][1] - links["BD"][1]) @ ab.T
    w = (diff - eye() * ((base @ diff).trace() / (2 * z))) / z
    return ac.T @ ad, ac.T @ w @ base @ w.T @ ac


def kernel(u, s, t):
    z = s.trace()
    if not (z > 0 and (abs(t) + (z / 2).sqrt()) ** 2 < 5):
        raise ArithmeticError("Outside series range")
    n = 64
    # Total degree m+j+h in the cosine and Bessel expansions. h=0,1 for J0,J2.
    bound = arb(2 * (n + 1) * 5**n) / factorial(n)
    bands = []
    for h in (0, 1):
        v = arb(0)
        for r in range(h, n):
            for m in range(r - h + 1):
                j = r - m - h
                v += (
                    (-t * t) ** m
                    * (-z / 2) ** j
                    * (z / 2) ** h
                    * factorial(r + 1)
                    / (factorial(2 * m) * factorial(j) * factorial(j + 2 * h))
                )
        bands.append(v + arb(0, bound.upper()))
    b0, b2 = bands
    return (eye() * (b0 + b2) - s * (2 * b2 / z)) @ u


def certify(data, err):
    names = ("A", "B", "C", "D")
    keys = ("AB", "AC", "AD", "BC", "BD")
    pairs = {k: [] for k in keys}
    for width in (24, 48):
        c = coefficients(width, 0)
        self_m = {k: response(data[k], c, err) for k in names}
        for v in self_m.values():
            positive(v - eye() * arb("8e-10"))
        f = {k: frame(v) for k, v in self_m.items()}
        if width == 24:
            left, right = f["C"], f["D"]
        for link in keys:
            pairs[link].append(f[link[0]] @ response(data[link], c, err) @ f[link[1]])
    u, s = close_quad({k: relation(*v) for k, v in pairs.items()})
    results = []
    for stop in (0, 59, 88):
        pred = kernel(u, s, arb(stop) / (24 * arb(6).sqrt()))
        actual = left @ response(data["CD"], coefficients(24, stop), err) @ right
        delta = max(abs(v).upper() for v in (actual - pred).flat)
        reverse = max(abs(v).lower() for v in (actual + pred).flat)
        results.append({"count": stop, "max_error": delta, "reversed": reverse})
    return results


def certify_spectrum(data, err):
    """All real mixtures in each triangle, with truncation and increment errors."""
    coeff = [coefficients(r, 0) for r in (12, 24, 48)]
    # Each entry of the full self matrix has absolute value <= 12/5.
    tail = 4 * (-arb(128) / 3).exp() * arb(24) / 5
    margin = arb("1e-15")
    if not 19 * tail < margin:
        raise ArithmeticError("Tail exceeds the margin")
    for name in "ABCDE":
        a, x, y = [response(data[name], c, err) for c in coeff]
        for h in (x, y - x * arb("0.061"), x * arb("0.066") - y, x * 18 - a):
            positive(h - eye() * margin)
    # Estimate the two tails and the separate sub-band at 1/48.
    sup = (-arb(9) / 2).exp()
    lo = arb("0.066") / (1 - arb(6 * 24 * 24**2) / (2 * 400**2))
    hi = 18 * sup
    floor = (arb("0.061") - sup) / (1 - sup)
    if not (lo + hi < arb("0.30") and floor > arb("0.05")):
        raise ArithmeticError("Frequency weights unresolved")
    return {
        "below_1_over_48": floor.lower(),
        "between_1_over_200_and_1_over_24": (1 - lo - hi).lower(),
    }


if __name__ == "__main__":
    phases = json.loads(
        (Path(__file__).parent / "local_pair_phases.json").read_text(), parse_float=str
    )["increments"]
    with ctx.workprec(150):
        for row in certify(phases, "1e-12"):
            print(row)
        print(certify_spectrum(phases, "1e-12"))
