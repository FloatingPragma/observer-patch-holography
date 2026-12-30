"""Bound ideal rest-phase sensitivity on the optically weighed target's six waits."""

from decimal import Decimal, localcontext
from fractions import Fraction as F
from itertools import combinations, product
from math import asin, ceil, cos, pi, sin
from pathlib import Path
from runpy import run_path
import gzip
import json

HERE = Path(__file__).resolve().parent
SURVEY = run_path(str(HERE.parent / "read.py"))
MASS = {"e": F("0.51099895069"), "mu": F("105.6583755"), "tau": F("1776.86")}
PLANCK = F("1.220890e22")  # CODATA 2022 Planck energy in MeV
PAIRS = tuple(combinations(MASS, 2))


def census():
    with gzip.open(HERE.parent / "reports.json.gz", "rt") as stream:
        z = json.load(stream)
    for width in ("3", "4"):
        panel = z[width]
        SURVEY["check_collar"](panel)
        for sense in (-1, 1):
            waits = []
            for program in range(6):
                prefix = f"{sense}/{SURVEY['B']}/{program}/"
                lit, late = (
                    panel["rows"][prefix + k] for k in ("flight", "late_payment")
                )
                assert lit["receipt"] == late["receipt"]
                assert lit["catch"][str(SURVEY["D"])] != late["catch"][str(SURVEY["D"])]
                a, b = SURVEY["read_row"](lit, SURVEY["B"], "flight", panel["topology"])
                waits.append(b - a)
            assert waits == [5, 4, 3, 2, 1, 0]
    return waits


def independent_95(gap, ticks):
    # Ideal equal dwell on independent balanced probes. Bracket the positive
    # amplitude cos(a) by an alternating Taylor remainder. The number of
    # interrogations needed is ceil(log(1-.9^2)/(2 log cos(a))).
    a = (gap * ticks) / 2
    assert 0 < a < 1
    lo = 1 - a * a / 2
    hi = lo + a**4 / 24
    with localcontext() as context:
        context.prec = 125

        def dec(r):
            return Decimal(r.numerator) / Decimal(r.denominator)

        k = Decimal("0.19").ln() / 2
        interval = tuple(ceil(k / dec(endpoint).ln()) for endpoint in (lo, hi))
        assert interval[0] <= interval[1] and interval[1] - interval[0] <= 2
        return interval


def pi_interval():
    # Machin's identity; each arctangent alternating series is bracketed
    # by two consecutive partial sums.
    def atan_bounds(x):
        terms = [(-1) ** j * x ** (2 * j + 1) / (2 * j + 1) for j in range(32)]
        return sorted((sum(terms), sum(terms[:-1])))

    lo, hi = atan_bounds(F(1, 5))
    left, right = atan_bounds(F(1, 239))
    return 16 * lo - 4 * right, 16 * hi - 4 * left


def design(waits):
    print(
        "pair   radians/Planck tick   95% coherent ticks   pi-shift ticks   95% independent 282-tick trials"
    )
    halfturn = {}
    pi_lo, pi_hi = pi_interval()
    for a, b in PAIRS:
        delta = (MASS[b] - MASS[a]) / PLANCK
        need = 2 * asin(0.9) / float(delta)
        t = pi / float(delta)
        ticks = round((pi_lo + pi_hi) / (2 * delta))
        assert max(abs(delta * ticks - x) for x in (pi_lo, pi_hi)) <= delta / 2
        halfturn[a, b] = ticks
        n = independent_95(delta, 282)
        print(f"{a}-{b}   {float(delta):.6g}   {need:.6g}   {t:.6g}   {n[0]:.5e}")
        # A single copy at each of the native waits: the product-state
        # trace-distance bound, squared. Success advantage is D/2.
        max_advantage_squared = delta**2 * sum(t * t for t in waits) / 16
        if (a, b) == ("e", "mu"):
            assert max_advantage_squared < F("1.60e-20") ** 2
            assert n[0] > 10**36
    # With the analyzer set to the lighter candidate's calculated phase
    # on each pair, enumerate the ideal half-turn contests. Integer timing
    # perturbs those deterministic outcomes by the bounded phase error above.
    for truth in MASS:
        possible = []
        for (a, b), t in halfturn.items():
            angle = float((MASS[truth] - MASS[a]) / PLANCK) * t
            p_a = cos(angle / 2) ** 2
            if truth in (a, b):
                assert abs(p_a - int(truth == a)) < 1e-12
                possible.append((truth,))
            else:
                possible.append((a, b))
        for winners in product(*possible):
            assert [s for s in MASS if winners.count(s) == 2] == [truth]
    assert 1 - 2 * sin(0.3 / 2) ** 2 > 0.955
    print("Total tick exposure of the three tests:", f"{sum(halfturn.values()):.6g}")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    design(census())
