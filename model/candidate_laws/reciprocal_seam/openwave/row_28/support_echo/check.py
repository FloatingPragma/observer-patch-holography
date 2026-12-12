"""Rational clock certificate for a synthetic release and two echo pairs."""

import argparse
from fractions import Fraction as Q
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent


def poly(x):
    return x**5 - x - 1


def radius(x):
    # (3,4) echo with K T = log x
    return 1 / ((x * x + x + 1) * (x - x**-3))


def ln(x):
    # 2 atanh(z). Remainder bounded by dropping all remaining denominators.
    z = (x - 1) / (x + 1)
    assert 0 < z < 1
    p = 2 * sum(z**j / j for j in range(1, 65, 2))
    return p, p + 2 * z**65 / (1 - z * z)


def bracket(low, high, square=False):
    """One outward decimal enclosure. Compare squares for the rate."""
    assert 0 <= low <= high
    k = 2 if square else 1
    base = 10**9
    a = int(float(low) ** (1 / k) * base) - 1
    b = int(float(high) ** (1 / k) * base) + 2
    assert 0 <= a and Q(a, base) ** k <= low <= high <= Q(b, base) ** k
    return [f"{v // base}.{v % base:09d}" for v in (a, b)]


def branch(flat):
    # Bounds from opposite signs at the endpoints. Uniqueness in README.
    d = 10**14
    p = 108628639329141 if flat else 116730397826141
    a, b = Q(p, d), Q(p + 1, d)
    if flat:
        assert radius(a) > 1 > radius(b)
        lo = hi = Q(1)
    else:
        assert poly(a) < 0 < poly(b)
        lo, hi = radius(b), radius(a)
        assert 0 < lo < hi < 1
    ka, kb = ln(a)[0], ln(b)[1]

    def forecast(n):
        # exp(K b) increases in exp(K a) and s at a finite return.
        def end(x, s):
            v = 1 / (x**n - 1) - s
            assert v > 0
            return 1 + 1 / v

        return bracket(ln(end(a, lo))[0] / kb, ln(end(b, hi))[1] / ka)

    return dict(
        x=[str(a), str(b)],
        s=["1", "1"] if flat else bracket(lo, hi),
        KT=bracket(ka, kb),
        HT=["0", "0"]
        if flat
        else bracket(ka**2 * (1 - hi**2), kb**2 * (1 - lo**2), True),
        returns={str(n): forecast(n) for n in [1, 3, 5]},
    )


def run():
    positive, flat = branch(False), branch(True)
    for r in [positive, flat]:
        assert Q(r["returns"]["3"][0]) < 4 < Q(r["returns"]["3"][1])
    assert Q(positive["returns"]["5"][0]) < 9 < Q(positive["returns"]["5"][1])
    assert Q(flat["returns"]["5"][1]) < Q("8.684")
    assert Q(positive["returns"]["1"][1]) < Q("1.089") < Q(flat["returns"]["1"][0])
    assert Q(1, 3) - Q(1, 4) > Q(1, 5) - Q(1, 8)
    return dict(
        scope="synthetic only, in units of T",
        known_pairs=[[3, 4], [5, 9]],
        held_launch=1,
        static=positive,
        flat_same_first=flat,
        impossible_pairs=[[3, 4], [5, 8]],
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--verify", action="store_true")
    if not __debug__:
        raise SystemExit("Enable assertions")
    text = json.dumps(run(), indent=1) + "\n"
    if parser.parse_args().verify:
        assert (HERE / "controls.json").read_text() == text
        print("Verified the static, flat and altered-return controls.")
    else:
        print(text, end="")
