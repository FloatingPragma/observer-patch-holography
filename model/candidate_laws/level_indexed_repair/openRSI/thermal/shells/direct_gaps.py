"""Check the six repeated direct transfers, the gap bounds and strict examples."""

from collections import deque
from contextlib import redirect_stdout
from fractions import Fraction as Q
from gzip import decompress
from io import StringIO
from itertools import accumulate, pairwise
import json
from pathlib import Path
from runpy import run_path

ONE = run_path(str(Path(__file__).with_name("one_payment.py")))
NAMES = {1723: "A", 1596: "B", 1856: "C", 1592: "F"}
ORDER = "F1 A1 B1 A2 C1 C2 A3 F2 F3 F4 A4 B2 B3 B4 A5 C3 C4 C5 A6 F5".split()
REPEATS = [
    ("A1", "B1", "A4", "B2"),
    ("B1", "A2", "B4", "A5"),
    ("A2", "C1", "A5", "C3"),
    ("C2", "A3", "C5", "A6"),
    ("A3", "F2", "A6", "F5"),
    ("F1", "A1", "F4", "A4"),
]


def extract(rows, links, rev):
    # After the full replay, independently consume the signed words of the pulse.
    books = {v: deque(bytes.fromhex(w)) for v, w in rows}
    counts = dict.fromkeys(NAMES, 0)
    visits = {}
    u = 1723
    for pos in range(1, 48):
        mark, port = divmod(books[u].popleft(), 8)
        assert port < 3
        v = links[u][port]
        payers = sorted((x for x in links[v] if x in links), reverse=rev)
        assert books[v].popleft() == 8 * mark + 3 + payers.index(u)
        if v in counts:
            counts[v] += 1
            visits[NAMES[v] + str(counts[v])] = pos
        u = v
    assert u == 1852 and not any(books.values())
    assert list(visits) == ORDER
    # The initial grant has no preceding receipt in this pulse.
    direct = {(x, y) for x, y in pairwise(visits) if visits[x] + 1 == visits[y]}
    assert direct == {(x, y) for a, b, c, d in REPEATS for x, y in [(a, b), (c, d)]}
    return visits


def polynomial(k, include_a):
    if include_a:
        return k**3 - 3 * k**2 - 6 * k + 4
    return k**2 - 2 * k - 6


def certificate(include_a):
    # With B12 = 1, test the linear identity on zero and a basis of
    # (B24, C12, C35, F12, A12). The last coordinate is unused for B,C,F.
    # After clearing (k+2)k(k²-1) the coefficients have degree at most five.
    for k in map(Q, range(2, 8)):
        for i in range(6):
            e, u, z, v, a = (Q(i == j) for j in range(5))
            if not include_a:
                a = Q(0)
            f = e + z + v - u  # F45 from the direct transfers
            # Each residual is nonnegative on a feasible comparison.
            # The strict nesting term v-u-a is positive.
            residual = (
                k * (1 - v)
                - 2 * f
                + 2 * (k * z - 2 * (1 + e - u)) / k
                + (k + 2) * (v - u - a)
            )
            upper = (
                k * residual / (k + 2)
                + (k - 2) * (u - (1 + 2 / k) / (k + 1))
                + 2 * (e - 2 / k)
                + k * (a - (2 / (k * (k - 1)) if include_a else 0))
            )
            assert upper * (k + 1) * (k - 1 if include_a else 1) == polynomial(
                k, include_a
            )


def predict(t):
    # Predict F45 without using the fifth receipt at F or any reading of A.
    scale = (t["B4"] - t["B1"]) / (t["B2"] - t["B1"])
    scale *= (t["C5"] - t["C2"]) / (t["C3"] - t["C1"])
    return (t["F4"] - t["F1"]) * scale - (t["F4"] - t["F2"])


def example(visits, k, delta, include_a):
    # Rational schedules approaching the infimum from above.
    e = 2 / k
    u = (1 + e) / (k + 1)
    a = 1 - 3 * u
    start = dict(A=0, B=delta / 8, C=a + 3 * delta / 8, F=-delta / 4)
    gaps = {
        "A": [
            a + delta / 4,
            u + delta / 4,
            2 * u - delta / 2,
            a + e + delta / 4,
            2 * u + delta / 4,
        ],
        "B": [Q(1), e / 2, e / 2],
        "C": [u, k * u, u, u],
        "F": [u + a + delta, u - delta / 2, u - delta / 2, k * u + delta],
    }
    time = {
        key + str(i): x
        for key, values in gaps.items()
        for i, x in enumerate(accumulate(values, initial=start[key]), 1)
    }
    assert set(time) == set(visits)
    # Strict order permits all other receipts to be spaced inside the gaps.
    assert all(time[x] < time[y] for x, y in pairwise(visits))
    for x, y, w, z in REPEATS:
        assert time[y] - time[x] == time[z] - time[w] > 0
    assert predict(time) == time["F5"] - time["F4"]
    stations = "ABCF" if include_a else "BCF"
    ratio = max(max(gaps[s]) / min(gaps[s]) for s in stations)
    assert k < ratio < k + 20 * delta


def order_bound():
    # Independent ratio caps. A's readings and all delay equalities are left free.
    chain = [s for s in ORDER if not s.startswith("A")]
    assert chain == "F1 B1 C1 C2 F2 F3 F4 B2 B3 B4 C3 C4 C5 F5".split()
    for x in map(Q, (1, 2, 3, 4, 9)):
        for y in map(Q, (1, 2, 3, 4, 9)):
            if x * y <= 2:
                continue
            limit = (4 * x + 4 * y + 12) / (x * y - 2)
            if x == y == 2:
                assert limit == 14
            for z in (max(Q(1), limit + Q(1, 10**10)), limit + 10):
                det = x * y * z - 4 * x - 4 * y - 2 * z - 12
                assert det > 0
                b = (y * z + z + 2 * y + 2) / det
                c = (x * z + 2 * z + 2 * x + 4) / det
                f = (x * y + 2 * y + 2 * x + 4) / det
                h = Q(1, 3)
                gaps = (h, c, h, f, f, h, b, b, h, c, c, h)
                times = dict(
                    zip(chain[1:], accumulate(gaps, initial=Q(0)), strict=True)
                )
                times["F1"] = times["F2"] - z * f
                assert all(times[a] < times[d] for a, d in pairwise(chain))
                for name, cap in zip("BCF", (x, y, z), strict=True):
                    row = [times[s] for s in chain if s[0] == name]
                    periods = [v - u for u, v in pairwise(row)]
                    assert max(periods) == min(periods) * cap
    print("Three separate ratio limits checked with arbitrary delays.")


def check():
    order_bound()
    with redirect_stdout(StringIO()):
        ONE["check"]()  # digest, preparations, both priorities, signed chains
    data = json.loads(decompress(ONE["DATA"].read_bytes()))
    cuts = []
    for setup, (rev, arms) in zip(ONE["opening"](), data, strict=True):
        assert rev == setup[0]
        for home, steps in arms[:2]:
            visits = extract(steps[1], setup[1], rev)
            p = {1469: 16, 1352: 24}[home]
            expected = {
                "A": [2, 4, 8, p, 32, 42],
                "B": [3, p + 1, 29, 31],
                "C": [5, 7, 33, 35, 41],
                "F": [1, 9, 11, p - 1, 43],
            }
            for station, positions in expected.items():
                assert [v for s, v in visits.items() if s[0] == station] == positions
            cuts.append(visits)
    assert len(cuts) == 4 and cuts[:2] == cuts[2:]
    uniform = {key: Q(key[1]) for key in cuts[0]}
    assert predict(uniform) == Q(23, 2)
    assert uniform["F5"] - uniform["F4"] == 1
    print("Uniform clocks, predicted and recorded F45", predict(uniform), 1)
    for include_a in (False, True):
        certificate(include_a)
        lo, hi = (Q(4), Q(5)) if include_a else (Q(3), Q(4))
        for step in range(64):
            mid = (lo + hi) / 2
            if polynomial(mid, include_a) < 0:
                lo = mid
            else:
                hi = mid
            if step >= 7:
                for visits in cuts:
                    example(visits, hi, hi - lo, include_a)
        assert polynomial(lo, include_a) < 0 < polynomial(hi, include_a)
        print("ABCF" if include_a else "BCF", "strict infimum", float(hi))


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
