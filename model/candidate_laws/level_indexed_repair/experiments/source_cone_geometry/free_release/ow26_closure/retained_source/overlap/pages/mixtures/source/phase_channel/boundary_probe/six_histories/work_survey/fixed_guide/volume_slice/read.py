"""Recover the constant-mean-volume date response from the archived paid work surveys."""

from collections import Counter
from fractions import Fraction as F
from itertools import pairwise
from math import prod
from pathlib import Path
from runpy import run_path


HERE = Path(__file__).resolve().parent
SURVEY = HERE.parents[1]
SIX = SURVEY.parent
M = run_path(str(SURVEY / "read.py"))
S = M["SIX"]
load, exact = M["load"], M["exact"]


def conditional_slopes():
    """Compare the actual earlier and held driver words, with their paid date reports."""
    src, _, panels, original = S["SOURCE"]["source_books"]()
    held = load(SIX / "books.json.gz")["3"]
    old = load(SIX.parents[2] / "books.json.gz")["3"]
    dates = load(SIX.parents[1] / "dates.json.gz")["3"]
    streams = S["held_streams"](held, old, original["3"], src, panels["3"], dates)
    slopes = []
    within = []
    for name in ("early first", "ordinary 73-96"):
        counts = Counter(pairwise(streams[name]))
        by_date = [
            [counts[h] for h in S["SECTOR"] if S["sums"](h) == d] for d in S["PAIR"]
        ]
        assert [sum(group) for group in by_date] == [4, 2]
        entropies = []
        for group in by_date:
            probabilities = [F(count, sum(group)) for count in group if count]
            # Every nonzero conditional probability on these two windows is dyadic, with numerator one.
            assert all(
                p.numerator == 1 and p.denominator.bit_count() == 1
                for p in probabilities
            )
            entropies.append(
                sum(p * (p.denominator.bit_length() - 1) for p in probabilities)
            )
        slopes.append(-1 + entropies[0] - entropies[1])
        within.append((2 * entropies[0] + entropies[1]) / 3)
    assert slopes == [0, F(-1, 2)]
    assert within[0] - within[1] == F(1, 3)
    print("Same 4:2 dates and same survey multiset; discovery minus held input entropy = 1/3 bit.")
    return slopes


def inside(interval, lower, upper):
    assert F(str(lower)) < interval.lo <= interval.hi < F(str(upper))


def square_free_part(n):
    """Return d with n = a²d and d square-free."""
    prime = 2
    odd = []
    while prime * prime <= n:
        exponent = 0
        while n % prime == 0:
            n //= prime
            exponent += 1
        if exponent % 2:
            odd.append(prime)
        prime = 3 if prime == 2 else prime + 2
    return prod(odd) * n


def scaled(interval):
    """Give outward integer bounds in units of 10^-18."""
    return interval.lo * 10**18 // 1, -((-interval.hi * 10**18) // 1)


def finite_gap(width, early, late):
    # Exactly 300 early and 300 late, starting at (200,200) date-11 readings.
    a, b = (tuple(map(int, scaled(v))) for v in (early, late))
    best = None
    runner_up = None
    for i in range(-200, 101):
        ai, bi = sorted((i * a[0], i * a[1]))
        for j in range(-200, 101):
            if i + j == 0:
                continue
            aj, bj = sorted((j * b[0], j * b[1]))
            lo, hi = ai + aj, bi + bj
            assert lo * hi > 0
            low, high = sorted((abs(lo), abs(hi)))
            if best is None or low < best[0]:
                if best is not None:
                    runner_up = (
                        best[0] if runner_up is None else min(runner_up, best[0])
                    )
                best = low, high, (i + 200, j + 200)
            elif runner_up is None or low < runner_up:
                runner_up = low
    lo, hi, counts = best
    assert hi < runner_up
    assert counts == {"3": (63, 300), "5": (23, 223)}[width]
    div = 600 * 10**18
    return M["Interval"](F(lo, div), F(hi, div)), counts


def main():
    single, double = load(SURVEY / "books.json.gz"), load(HERE.parent / "books.json.gz")
    slopes = conditional_slopes()
    tangents = {}
    gains = {}
    for width, r in single.items():
        pilots = r["cases"]["00/00"]
        for dose in (24, 96):
            geometries = {}
            for key in ("11", "12"):
                pilot = pilots["pilot" + key]
                for mode, book in (
                    ("late", pilot["book"]),
                    ("early", pilot["guide"]["book"]),
                ):
                    geometries[key, mode] = M["geometry"](
                        r["landmarks"], r["roster"], book, dose
                    )
            if dose == 96:
                # The genuine two-writer controls reproduce the same tetrahedra.
                fixed = double[width]
                assert fixed["landmarks"] == r["landmarks"]
                for history, case in fixed["cases"].items():
                    code = "".join(map(str, S["sums"](history.split("/"))))
                    for mode, shot in case["settings"].items():
                        g = M["geometry"](
                            fixed["landmarks"], fixed["roster"], shot["book"], dose
                        )
                        assert (
                            g == geometries[code, "early" if mode == "left" else "late"]
                        )
            d0, dl = (
                M["difference"](geometries["11", m], geometries["12", m])
                for m in ("late", "early")
            )
            if width == "3" and dose == 24:
                assert all(
                    geometries[d, "late"][0] == geometries[d, "early"][0]
                    for d in ("11", "12")
                )
                assert d0[1].sign() == 1
                continue
            dv = dl[1] - d0[1]
            slope = M["cross"](d0, dl) / dv
            eta = exact(1) / slope
            du = (exact(-1) * d0[1]) / dv
            # Both ends of this interval have positive mass in all four cells.
            for t in (F(-1, 100), F(1, 100)):
                p, q = F(2, 3) + t, F(1, 2)
                u = exact(F(1, 3)) + du * exact(t)
                assert max(0, p + q - 1) < u.lo <= u.hi < min(p, q)
            print(
                f"Collar {width}, dose {dose}: area slope {slope.mid():.12f}, gain {eta.mid():.9f}."
            )
            if dose == 24:
                inside(eta, -300.316, -300.315)
                continue
            tangents[width], gains[width] = slope, eta
            radicands = {g[3] * 36 * (6 * dose) ** 3 for g in geometries.values()}
            assert all(v.denominator == 1 for v in radicands)
            kernels = sorted(square_free_part(v.numerator) for v in radicands)
            assert len(set(kernels)) == 4
            distance, counts = finite_gap(width, dl[1], d0[1])
            expected = {"3": (4.7244e-10, 4.7246e-10), "5": (3.3928e-9, 3.3929e-9)}[
                width
            ]
            inside(distance, *expected)
            print(
                f"  Four square-free parts {kernels}; nearest differing date share with 600 records "
                f"{sum(counts)}/600, mean-volume gap {distance.mid():.12g}."
            )
    eta3 = gains["3"]
    inside(eta3, 814.31539, 814.31541)
    inside(gains["5"], 821.59024, 821.59027)
    residual = eta3 * tangents["5"] - exact(1)
    minimax = (tangents["3"] - tangents["5"]) / (tangents["3"] + tangents["5"])
    inside(residual, -0.008855, -0.008854)
    inside(minimax, 0.004446, 0.004448)
    assert slopes[0] == 0
    inside(eta3 * exact(-slopes[1]), 407.15769, 407.15771)
    print(
        f"Held 3→5 residual {residual.mid():.10f}; common-gain worst residual ≥ {float(minimax.lo):.10f} bits per unit share."
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
