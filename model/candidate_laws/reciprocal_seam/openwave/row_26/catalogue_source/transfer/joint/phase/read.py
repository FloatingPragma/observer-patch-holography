"""Calorimetry with uncertain pulse ages on the joint receiver's two registers."""

import argparse
import json
from fractions import Fraction as F
from math import comb, factorial
from pathlib import Path

from flint import arb, ctx
from sympy import Matrix, zeros

from .. import read as j

HERE = Path(__file__).resolve().parent
S = j.source
KEYS = ((1, 0), (2, 0), (3, 1), (4, 1))
# Hundredths of an energy unit. Selected by minimax search on a finite grid.
GAINS = (-2371, 8255, -29843, 12856)
K = (4, 7)
real = j.real


def delays(order):
    """A probability polynomial killing both sets of even harmonics."""
    out = [F(1)]
    roots = set()
    for k in K:
        c = 1 - F(k, 18)
        first = 2 * c * c - 1
        prior, current = 1, first
        for _ in range(order):
            assert -1 < current < 1
            roots.add(current)
            nxt = [F(0)] * (len(out) + 2)
            for n, p in enumerate(out):
                nxt[n] += p
                nxt[n + 1] -= 2 * current * p
                nxt[n + 2] += p
            out = nxt
            prior, current = current, 2 * first * current - prior
    assert len(roots) == 2 * order and min(out) > 0
    mass = sum(out)
    return [p / mass for p in out]


def terms(k, key):
    """Character of each displaced Gaussian, minus the blank, before phase averaging."""
    i, bit = key
    f, g = [(arb(36 * z) / (36 - z)).sqrt() for z in K]
    v, w = 3 * (4 * f + 14 * g), 63 * g
    assert v > 40 and (v - 40) * (2 * w - 40) > w * w
    a = 6 * arb.pi() * i / j.N
    vectors = S.seed(k)[0]
    for m in range(-13, 14, 2) if bit else (0,):
        b = 9 * arb.pi() * m / 119
        coeff = (arb(i) / j.N).sinc_pi() * (arb(m) / 2).sinc_pi()
        coeff *= (-(v * a * a + 2 * w * a * b + 2 * w * b * b) / 2).exp()
        for u in vectors:
            z = 6 * k * (a * int(u[0]) + b * int(u[0] - u[1])) / arb(36 - k).sqrt()
            yield real(S.LIVE[k]) * coeff / (4 * len(vectors)), z


def rapid(prices):
    """An envelope uniform in the squared cosine at the detector."""
    gains = [arb(w) / 100 for w in GAINS]
    assert sum(map(abs, gains)) < 534
    for k in K:
        terms_k = [
            (w * a, z)
            for w, key in zip(gains, KEYS, strict=True)
            for a, z in terms(k, key)
        ]
        curvature = sum(abs(a) * z**4 / 12 for a, z in terms_k)
        assert curvature < arb(1) / 5
        for n in range(201):
            u = arb(n) / 200
            y = u.sqrt()
            score = sum(a * ((z * y).cos() - 1) for a, z in terms_k)
            assert abs(score - 2 * prices[k] * u) < arb("0.000031")
    assert arb("0.000031") + arb(1) / 1600000 + arb("1e-20") < arb("0.000032")
    return {
        "characters": KEYS,
        "gain_in_hundredths": GAINS,
        "bank_error": "0.000032",
        "contrast_tolerance": "0.000001",
    }


def filtered(prices):
    """Use a common extra delay on the detector copies. Uniform over all starting ages."""
    p = delays(4)
    columns = {}
    for k in K:
        for key in (KEYS[0], KEYS[1], KEYS[3]):
            poly, err = arb(0), arb("1e-24")
            for a, z in terms(k, key):
                poly += a * sum(
                    (-z * z) ** n * comb(2 * n, n) / (4**n * factorial(2 * n))
                    for n in range(1, 5)
                )
                err += abs(a) * z**10 / factorial(10)
            columns[k, key] = (poly, err)
    answers = {}
    for name, key, cap, tol in (
        ("first", KEYS[1], "0.000008", "0.000002"),
        ("both", KEYS[3], "0.000001", "0.000010"),
    ):
        x, y = KEYS[0], key
        a, b, c, d = (columns[k, z][0] for k in K for z in (x, y))
        det = a * d - b * c
        assert abs(det) > arb("1e-8")
        u = (prices[4] * d - prices[7] * b) / det
        v = (prices[7] * a - prices[4] * c) / det
        for k in K:
            assert abs(u) * columns[k, x][1] + abs(v) * columns[k, y][1] < arb(cap)
        assert 2 * arb(cap) + (abs(u) + abs(v)) * arb(tol) < arb(1) / 1440
        answers[name] = {
            "characters": [x, y],
            "gains": [j.fmt(u), j.fmt(v)],
            "bank_error": cap,
            "contrast_tolerance": tol,
        }
    return {"delay_probabilities": list(map(str, p)), **answers}


def advance(C, wave):
    moments, work, rows = wave
    after = []
    total = zeros(18)
    for p, z in rows:
        e = z[:15, :]
        b = z[15:, :] - C.T * e / 3
        next_z = (e + C * b / 3).col_join(b)
        after.append((p, next_z))
        total += p * next_z * next_z.T
    assert total == moments
    return moments, work, after


def raw(C, waves):
    M = C.T * (waves[4][0] - waves[7][0])[:15, :15] * C / 4
    e = Matrix([1, -1, 0])
    x, d = M[0, 0], e.dot(M * e)
    v, w = (3 * x - d) / 4, d / 7
    assert v == -w == F(9, 20)
    assert (32 * v + 29 * w) / 648 == F(1, 480)
    # If x,d each have error at most 0.01, then v,w have errors
    # at most 0.01 and 0.01/7 respectively.
    coeff = []
    for k in K:
        angle = (1 - arb(k) / 18).acos()
        coeff.append((36 - k) * angle / (648 * angle.sin()))
    assert (coeff[0] + coeff[1] / 7) / 100 < arb(1) / 1440
    return {
        "square_tolerance": "0.01",
        "loop_square": str(x),
        "difference_square": str(d),
        "traces": [str(v), str(w)],
        "delay_probabilities": list(map(str, delays(1))),
    }


def control(C, waves, prices):
    orig = j.receiver(C, waves)
    changed = j.receiver(C, {4: advance(C, waves[4]), 7: waves[7]})

    def char(p, q, key):
        a, b = key
        return sum(
            (x - y) * (-1) ** (b * (m % 2)) * (arb(2 * a * (m // 2)) / j.N).cos_pi()
            for m, (x, y) in enumerate(zip(p, q, strict=True))
        )

    results = {}
    for name, key in (("first", KEYS[1]), ("both", KEYS[3])):
        _, gain = j.weights(orig, [KEYS[0], key], [prices[4], prices[7]])
        error = sum(
            g * char(changed[4], orig[4], k)
            for g, k in zip(gain, (KEYS[0], key), strict=True)
        )
        assert error + prices[4] - prices[7] < 0
        results[name] = j.fmt(error)
    robust = []
    for data in (orig, changed):
        price = sum(
            w * char(data[4], data[7], k) / 100
            for w, k in zip(GAINS, KEYS, strict=True)
        )
        assert abs(price - prices[4] + prices[7]) < arb("0.000064")
        robust.append(j.fmt(price))
    slopes = []
    for panel in (j.inner, lambda p: p):
        q = panel(orig[7])
        change = j.slope(panel(changed[4]), q) - j.slope(panel(orig[4]), q)
        assert change < arb("-0.000006")
        slopes.append(j.fmt(change))
    return {
        "false_price_changes": results,
        "slope_changes": slopes,
        "four_character_prices": robust,
    }


def run(collider=None):
    old = ctx.prec
    try:
        ctx.prec = 159
        data, start, links, _, D, C = S.fixture(collider)
        waves = {k: S.pulse(C, k) for k in K}
        j.balance(start, links, D, C, waves)
        prices = {}
        for k in K:
            theta = (1 - arb(k) / 18).acos()
            prices[k] = real(waves[k][1]) * theta / (4 * theta.sin())
        assert prices[4] - prices[7] > arb(1) / 1440
        return dict(
            release=data["release"],
            run=data["run"],
            manifest_sha256=data["manifest_sha256"],
            lead=data["lead"],
            net=j.fmt(prices[4] - prices[7]),
            raw=raw(C, waves),
            control=control(C, waves, prices),
            simultaneous=rapid(prices),
            filtered=filtered(prices),
        )
    finally:
        ctx.prec = old


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("assertions required")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--collider", type=Path)
    parser.add_argument("--verify", action="store_true")
    args = parser.parse_args()
    text = json.dumps(run(args.collider), indent=2)
    if args.verify:
        assert json.loads(text) == json.loads((HERE / "readings.json").read_bytes())
        print(
            "Verified the shifted control, exact traces and both finite price bounds."
        )
    else:
        print(text)
