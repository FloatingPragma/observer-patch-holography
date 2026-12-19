"""A deterministic tag of a received journal, with an eight-outcome entropy test."""

import argparse
import json
from pathlib import Path

import numpy as np
from flint import acb, arb, ctx

from ...unison_loom import balance
from . import generate, interval as iv


def probabilities(coeff):
    """Fourier coefficients of the four answer probabilities, degree at most four."""

    def plus(c):
        v = {0: c[0], 1: c[1], -1: c[2]}
        return {
            k: sum(
                a * b.conjugate()
                for i, a in v.items()
                for j, b in v.items()
                if i - j == k
            )
            for k in range(-2, 3)
        }

    def choices(c):
        p = plus(c)
        return (p, {k: int(k == 0) - x for k, x in p.items()})

    return [
        {
            k: sum(a * b for i, a in p.items() for j, b in q.items() if i + j == k)
            for k in range(-4, 5)
        }
        for p in choices(coeff[0])
        for q in choices(coeff[1])
    ]


def integrate(poly, lo, hi, *, gaussian):
    out = acb(0)
    for k, c in poly.items():
        ik = acb(0, k)
        if gaussian:
            root = arb(2).sqrt()
            a = ((lo - ik) / root).erf()
            b = 1 if hi is None else ((hi - ik) / root).erf()
            mass = (-arb(k * k) / 2).exp() * (b - a)
        else:
            mass = (hi - lo) if k == 0 else ((ik * hi).exp() - (ik * lo).exp()) / ik
        out += c * mass
    if not out.imag.contains(0):
        raise ArithmeticError("complex probability")
    return out.real


def setup():
    # Two translates of the moment-preserving stencil. Both have a window inside B.
    step, w = iv.stencil()
    h = arb(1) / 100
    eps = arb(1) / 1000
    left, right = arb(125) / 100, arb(140) / 100
    windows = []
    for start, sgn in [(arb(8) / 100, 1), (arb(18) / 100, -1)]:
        for j, weight in enumerate(w):
            a = start + j * step
            b = a + h
            if not (
                (j == 4 and a > left and b < right)
                or (j != 4 and (b < left or a > right))
            ):
                raise ArithmeticError("bin membership")
            if not (2 / arb.pi()).sqrt() * (-b * b / 2).exp() > eps * abs(weight):
                raise ArithmeticError("negative conditional density")
            windows.append((a, b, sgn * weight, j == 4))
    return left, right, eps, windows


def finite(coeff):
    left, right, eps, windows = setup()
    p, q, d = [], [], []
    for poly in probabilities(coeff):
        total = integrate(poly, arb(0), None, gaussian=True)
        hit = integrate(poly, left, right, gaussian=True)
        terms = [
            eps * w * integrate(poly, a, b, gaussian=False) for a, b, w, _ in windows
        ]
        if not sum(terms).contains(0):
            raise ArithmeticError("changed unlabelled outcome")
        slope = sum(z for z, row in zip(terms, windows, strict=True) if row[3])
        p.append(hit)
        q.append(total - hit)
        d.append(slope)
    if not (sum(p) + sum(q)).contains(1) or not sum(d).contains(0):
        raise ArithmeticError("inconsistent label or normalization")
    if not all(min(a, b) > abs(g) for a, b, g in zip(p, q, d, strict=True)):
        raise ArithmeticError("invalid probabilities")
    derivative = -sum(g * (a / b).log() for a, b, g in zip(p, q, d, strict=True))

    def entropy(t):
        values = [a + t * g for a, g in zip(p, d, strict=True)] + [
            b - t * g for b, g in zip(q, d, strict=True)
        ]
        return -sum(z * z.log() for z in values)

    change = entropy(1) - entropy(-1)
    # Use the mean-value bound on S'' over the entire path for a finite error.
    curvature = sum(
        g**2 * (1 / (a - abs(g)) + 1 / (b - abs(g)))
        for a, b, g in zip(p, q, d, strict=True)
    )
    if not abs(derivative) > curvature:
        raise ArithmeticError("unresolved entropy sign")
    return dict(
        hit=p,
        miss=q,
        change_in_hit=d,
        derivative=derivative,
        curvature=curvature,
        endpoint_difference=change,
        complete=entropy(0),
    )


def refine(coeff, binary, n):
    """Keep each window separately plus the two residual cells of the binary label."""
    _, _, eps, windows = setup()
    derivative, change, curvature = arb(0), arb(0), arb(0)
    residual = []
    for i, poly in enumerate(probabilities(coeff)):
        mass = [binary["miss"][i], binary["hit"][i]]
        check = [-binary["change_in_hit"][i], binary["change_in_hit"][i]]
        for a, b, w, hit in windows:
            dx = (b - a) / n
            for j in range(n):
                lo, hi = a + j * dx, a + (j + 1) * dx
                base = integrate(poly, lo, hi, gaussian=True)
                slope = eps * w * integrate(poly, lo, hi, gaussian=False)
                if not base > abs(slope):
                    raise ArithmeticError("negative entry")
                mass[hit] -= base
                check[hit] -= slope
                derivative -= slope * base.log()
                curvature += slope**2 / (base - abs(slope))
                plus, minus = base + slope, base - slope
                change += minus * minus.log() - plus * plus.log()
        if not all(z > 0 for z in mass) or not all(z.contains(0) for z in check):
            raise ArithmeticError("residual or marginal mismatch")
        residual.extend(mass)
    if not abs(derivative) > 0:
        raise ArithmeticError("unresolved refinement")
    return dict(
        pieces=n,
        outcomes=4 * (24 * n + 2),
        residual_min=min(residual),
        monotone_certified=bool(abs(derivative) > curvature),
        derivative=derivative,
        curvature=curvature,
        endpoint_difference=change,
        with_tag_derivative=change / 2,
        conditional_derivative=derivative - binary["derivative"],
    )


def tag(info, tape, x):
    """Use only the three recorded divergence readings of the first opening."""
    D, independent = balance.design(info)
    Q = D[independent[:3]].astype(int)
    np.testing.assert_array_equal(Q @ Q.T, 3 * np.eye(3))
    np.testing.assert_array_equal(Q @ balance.loops(info, D), 0)
    z = []
    for q in Q:
        z.append(
            sum(
                int(q[e])
                * (arb(float(tape["lo"][0, e])) + arb(float(tape["hi"][0, e])))
                for e in np.flatnonzero(q)
            )
            / 6
        )
    total = sum((1 + (v / arb(2).sqrt()).erf()) / 2 for v in z)
    u = total - total.floor()
    left, right, eps, windows = setup()
    g = arb(0)
    for a, b, w, _ in windows:
        if a < x and x < b:
            g += w
        elif not (x < a or b < x):
            raise ValueError("unresolved window")
    threshold = (1 + eps * g / ((2 / arb.pi()).sqrt() * (-x * x / 2).exp())) / 2
    if not (u < threshold or u > threshold):
        raise ValueError("unresolved tag")
    return dict(
        homes=list(map(int, independent[:3])),
        z=z,
        u=u,
        threshold=threshold,
        label=bool(left < x and x < right),
        tag=1 if u < threshold else -1,
    )


def run(base):
    info, tape, signs = iv.record(base)
    with ctx.workprec(192):
        x, c = iv.coefficients(info, tape)
        data = finite(c)
        # Independent integral for the register retaining the full measured magnitude.
        raw = (
            sum(
                sgn * iv.integral(c, arb(a) / 100, 128) for a, sgn in [(8, 1), (18, -1)]
            )
            / 1000
        )
        if not abs(raw) > 0:
            raise ArithmeticError("unresolved full register")
        return dict(
            key=generate.KEYS[0],
            observed=signs[1, [0, 64]].tolist(),
            detector=tag(info, tape, x),
            finite=data,
            refined=[refine(c, data, n) for n in (1, 2, 4, 8, 16)],
            full_derivative=raw,
            full_endpoint_difference=2 * raw,
        )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("base", type=Path)
    result = run(parser.parse_args().base)
    report = json.dumps(result, indent=1, default=lambda x: x.str(14)) + "\n"
    print(report)
    (generate.HERE / "selector.json").write_text(report)
