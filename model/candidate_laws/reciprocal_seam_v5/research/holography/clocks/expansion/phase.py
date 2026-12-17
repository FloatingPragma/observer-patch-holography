"""Determine a modular beat and test its rate from one observer's recorded local pilots."""

import json
from cmath import exp
from itertools import combinations
from math import atan, floor, log, pi, sin

import numpy as np
import sympy as sy
from mpmath.ctx_iv import MPIntervalContext

from . import pulses

I = sy.I
x = sy.Symbol("x", real=True)
z = sy.Symbol("z")
LATE = [16, 18, 21, 528, 532, 535]


def pilots(edges, observer, receiver=None):
    """Exact coefficients of the phase-cycled occupation difference, see README."""
    cut = pulses.marks(edges)[observer]
    rooted = edges[cut:] + edges[:cut]
    i = pulses.STATIONS[observer]
    end = pulses.STATIONS[receiver or observer]
    delta = pulses.marks(edges)[receiver or observer] - cut
    ages = list(range(14)) + LATE if receiver is None else list(range(1, 8)) + LATE
    reads = []
    for n, row in enumerate(pulses.follow(rooted, 6 * max(LATE) + delta, i)):
        if (n - delta) % 6 == 0 and (n - delta) // 6 in ages:
            # With the uniform reference and normalized local contrast,
            # the differences at 0/pi and 3pi/2/pi/2 equal these rationals over sqrt(6).
            a, b = row[end]
            reads.append(
                [
                    (n - delta) // 6,
                    str(2 * (sy.Rational(a, 1 << n) - sy.Rational(1, 7))),
                    str(2 * sy.Rational(b, 1 << n)),
                ]
            )
    return reads


def polynomial(reads):
    """Cyclic polynomial and rational weights from public phase measurements only."""
    m = [
        sy.Rational(1, 7) + (sy.Rational(a) + I * sy.Rational(b)) / 2
        for _, a, b in reads[:14]
    ]
    hankel = sy.Matrix(7, 7, lambda i, j: m[i + j])
    cs = list(hankel.inv() * (-sy.Matrix(m[7:]))) + [sy.Integer(1)]
    # A simple finite spectrum gives m[k] = sum w_j lambda_j^k.
    p = sum(c * z**i for i, c in enumerate(cs))
    num = sum(
        cs[i] * sum(m[k] * z ** (i - 1 - k) for k in range(i)) for i in range(1, 8)
    )
    cayley = (1 - I * x) / (1 + I * x)

    def pull(f, k):
        return sy.cancel((1 + I * x) ** k * f.subs(z, cayley)).expand()

    poly = sy.Poly(pull(p, 7), x).monic()
    P = sy.Poly(poly.as_expr(), x, domain=sy.QQ)
    assert P.degree() == 7 and P.gcd(P.diff()).degree() == 0
    # w_j = num(lambda_j)/p'(lambda_j). Reduce exactly modulo the root polynomial.
    ext = sy.QQ_I
    inv = sy.invert(pull(p.diff(z), 6), P.as_expr(), x, domain=ext)
    w = sy.rem(inv * pull(num, 6), P.as_expr(), x, domain=ext)
    W = sy.Poly(w, x, domain=sy.QQ)
    return P, W


def spectrum(P, W):
    intervals = P.intervals(eps=sy.Rational(1, 10**24))
    assert len(intervals) == 7
    readings = []
    for (a, b), multiplicity in intervals:
        assert b >= a >= 0 and multiplicity == 1
        lo = hi = sy.Rational(0)
        for c in W.all_coeffs():
            lo, hi = min(lo * a, lo * b) + c, max(hi * a, hi * b) + c
        assert hi - lo < sy.Rational(1, 10**12) and 0 < lo <= hi < 1
        readings.append((2 * atan(float((a + b) / 2)), float((hi + lo) / 2)))
    return readings


def waits(angles):
    """Positive finite wait with vanishing Fourier coefficients on all nonzero gaps."""
    prob = [1.0]
    for left, right in combinations(angles, 2):
        gap = right - left
        assert 0 < gap < pi
        m = floor(pi / gap)
        taps = [sin(gap), -sin((m + 1) * gap), sin(m * gap)]
        assert min(taps) > 0
        next_prob = [0.0] * (len(prob) + m + 1)
        for k, p in enumerate(prob):
            for j, x0 in zip((0, m, m + 1), taps, strict=True):
                next_prob[k + j] += p * x0 / sum(taps)
        prob = next_prob
    assert abs(sum(prob) - 1) < 1e-12
    for a, b in combinations(angles, 2):
        assert abs(sum(w * exp(1j * j * (a - b)) for j, w in enumerate(prob))) < 1e-12
    return prob


def decode(reads, polynomials):
    P, W = polynomials
    eig = spectrum(P, W)
    assert eig[0][0] == 0 and abs(eig[0][1] - 1 / 7) < 1e-14
    choice = next(i for i, (_, w) in enumerate(eig) if w > 1 / 7 + 1e-12)
    omega, q = eig[choice]
    ds = omega / log(7 * q)
    reserved = {}
    for n, a, b in reads[14:]:
        measured = 1 / 7 + (float(sy.Rational(a)) + 1j * float(sy.Rational(b))) / 2
        prediction = sum(w * exp(-1j * n * t) for t, w in eig)
        assert abs(measured - prediction) < 1e-11
        reserved[n] = [round(measured.real, 11), round(measured.imag, 11)]
    reverse = abs(complex(*reserved[16]).imag) * 2
    assert reverse > 0.001
    return {
        "cayley": str(P.as_expr()),
        "weight": str(W.as_expr()),
        "line": choice,
        "angle": round(omega, 12),
        "diagonal": round(q, 12),
        "modular_step": round(ds, 11),
        "wait_stop": len(waits([v for v, w in eig])) - 1,
        "held": reserved,
        "reverse_error_at_16": round(reverse, 8),
    }


def interval_lines(P, W):
    """Outward intervals for every absolute modular period, principal relative lifts."""
    iv = MPIntervalContext()
    iv.dps = 35

    def rat(q):
        return iv.mpf(int(q.p)) / int(q.q)

    pairs = []
    for (a, b), _ in P.intervals(eps=sy.Rational(1, 10**35)):
        t = iv.mpf([rat(a).a, rat(b).b])
        w = iv.mpf(0)
        for coeff in W.all_coeffs():
            w = w * t + rat(coeff)
        pairs.append((2 * iv.atan2(t, 1), w))
    return {
        (i, j): abs((b - a) / iv.log(v / w))
        for (i, (a, w)), (j, (b, v)) in combinations(enumerate(pairs), 2)
    }


def period_control(choices):
    rows = []
    for i, u in choices["L"].items():
        for j, v in choices["C"].items():
            r = u / v if u > v else v / u
            # Even relative calibration errors of .15% at each observer do not close the gap.
            assert r * 9985 * 512 > 10015 * 513
            rows.append((float(r.a), i, j))
    r, i, j = min(rows)
    return {"tested": len(rows), "closest": [i, j], "least_ratio": round(r, 10)}


def cross(edges, receiver, spec):
    """Let the other receiver infer L's weight using its own local calibration."""
    data = pilots(edges, "L", receiver)

    def q(row):
        _, a, b = row
        return 1 / 7 + (float(sy.Rational(a)) + 1j * float(sy.Rational(b))) / 2

    roots = np.exp(-1j * np.array([t for t, w in spec[receiver]]))
    v = np.stack([roots**n for n in range(1, 8)])
    modes = np.linalg.solve(v, np.array([q(r) for r in data[:7]]))
    w = abs(modes) ** 2 / np.array([w for t, w in spec[receiver]])
    assert np.max(abs(w - np.array([a for _, a in spec["L"]]))) < 1e-10
    errors = [abs(roots ** r[0] @ modes - q(r)) for r in data[7:]]
    assert max(errors) < 1e-10
    return {
        "first_seven": data[:7],
        "delivered": [round(float(v), 10) for v in w],
        "held": [[round(q(r).real, 11), round(q(r).imag, 11)] for r in data[7:]],
    }


def compare(report):
    paths = [pulses.path(report, i) for i in range(2)]
    result = {}
    choices = {}
    spec = {}
    for observer in "LCR":
        reads = [pilots(e, observer) for e in paths]
        assert reads[0] == reads[1]
        polynomials = polynomial(reads[0])
        choices[observer] = interval_lines(*polynomials)
        spec[observer] = spectrum(*polynomials)
        result[observer] = dict(pilot=reads[0][:14], **decode(reads[0], polynomials))
    result["own_hit"] = period_control(choices)
    result["from_L"] = [{name: cross(e, name, spec) for name in "CR"} for e in paths]
    return result


if __name__ == "__main__":
    pulses.dump(
        "phase.json", compare(json.loads((pulses.HERE / "contacts.json").read_text()))
    )
