"""Time a series of returns to 40 and bound the release reading withheld at 19."""

from collections import Counter
from fractions import Fraction as Q
from functools import cache
from math import isqrt
from pathlib import Path
from runpy import run_path

E = run_path(str(Path(__file__).with_name("enclosed.py")))
T = E["T"]
LOW = Q(314159, 100000)
HIGH = Q(355, 113)


def minimum_gaps(g):
    """Energy times duration divided by pi hbar, for g+1 distinct certain readings."""
    assert g >= 1
    pair = 16 / (3 * HIGH)
    values = [Q(g * g, g + 1)]
    for j in range(1, g):
        # j copies of the shortest gap in at most g-j+1 consecutive blocks.
        run = g // (g - j + 1)
        assert run == -(-j // (g - j + 1))
        unit = Q(run, run + 1)
        price = Q(g, 2) * pair if 2 * j <= g else (g - j) * pair + (2 * j - g) * unit
        values.append(max(g * unit, price))
    return min(values)


@cache
def cost(n, noisy):
    if noisy:
        return E["bound"](n, Q(1, 50))
    return max(minimum_gaps(n - 1), E["bound"](n))


def enclosures():
    panel = T["load"](T["EX"] / "two_readings.json.gz", T["PANEL"])
    drives = T["load"](E["SKY"] / "drives.json.gz", T["DRIVES"])
    counts = Counter()
    for r, q in zip(panel, drives, strict=True):
        w = T["decode"](r, q[3])
        source = 10 if r[2] == r[3] else 3
        for u, seq in w.items():
            assert sum(1 if v < 0 else -1 for v in seq) == 103 * int(u == source)
            for v in w:
                assert seq.count(-v) == w[v].count(u)
        path = (40, 23, 10) if source == 10 else (40, 23, 10, 3)
        answers = E["read"](w[source])
        turns = 7 if source == 10 else 3
        ends = [i for i, v in enumerate(w[40]) if v > 0]
        assert len(ends) == 3 * turns + 1
        blocks = [w[40][a + 1 : b + 1] for a, b in zip(ends[::3], ends[3::3])]
        assert blocks == [(-23, 23, -42, 23, -42, 23)] * turns
        windows = []
        previous = 0
        for i in range(1, 3 * turns, 3):
            a, b = E["window"](w, path, i, i + 3)
            assert previous < a < b
            previous = b
            observed = answers[a - 1 : b]
            assert len(set(observed)) == len(observed)
            issues = [v for x, v in observed if v < 0]
            assert len(set(issues)) == 3
            assert all(len(set(issues[j : j + 3])) == 3 for j in range(len(issues) - 2))
            windows.append((a, b, len(issues)))
        counts[source, int(r[0]), tuple(windows)] += 1
    assert len(counts) == 4 and set(counts.values()) == {72}
    assert {(u, f) for u, f, _ in counts} == {(u, f) for u in (3, 10) for f in (0, 1)}
    return {(u, f): w for u, f, w in counts}


def optical(loss):
    """Rational lower Riemann sums for the geometric factor of the bound."""
    if loss:
        assert loss == Q(3, 100)
        t = Q(1, 100)
        h0 = Q(3, 4)
        sine = Q(9999, 10000)
        assert t * t * (3 - 2 * t) - loss * t * (2 - t) < -(1 / sine**2 - 1) / h0
    delta = loss / (Q(1, 2) - loss)
    bins = 1024
    scale = 10**9
    total = 0
    for i in range(bins):
        x = Q(i, bins)
        total += scale // (1 + delta - Q(3, 8) * x * x * (3 - x))
    return (3 - loss) * Q(total, 2 * scale * bins)


def controls():
    # Exact exterior identities for F^2(1)=f and F^2(k)=n^2 f. Include negative Lambda.
    signs = set()
    for p, k, n in [
        (Q(4), Q(2), Q(1)),
        (Q(5), Q(3), Q(6, 5)),
        (Q(20), Q(4), Q(2)),
        (Q(10**6), Q(2), Q(1)),
        (Q(3) + Q(1, 10000), Q(2), Q(1)),
    ]:
        m = 1 / p
        h = 1 - (n / k) ** 2
        L = 1 - 1 / k

        def A(t):
            return (p - 3) * t * (2 - t) + t * t * (3 - 2 * t)

        f = m * A(L) / h
        lam = 1 - 2 * m - f
        signs.add(lam > 0)
        assert f > 0 and 1 - 2 * m / k - lam * k * k == n * n * f
        c = (n * n - 1) / (k * k - 1)
        b = 2 / (k * (k + 1))
        P = m / f
        assert lam / m == b - c / P and 1 / f == 1 - c + (2 + b) * P
        assert P < Q(8, 5)
        assert 1 + 4 * c / 3 <= n and 1 - c >= 1 / n
        J = 1 + 4 * c / 3 + 5 * P / 8
        assert J**2 <= n**2 * (1 + 2 * P) <= n**3 / f
        assert (1 - lam / m) * n**3 / (f * J**2) >= Q(2, 3)
        for i in range(17):
            t = L * i / 16
            x = 1 / (1 - t)
            W = 1 - 2 * m / x - lam * x * x
            assert W > 0 and W / x**2 == f * (1 - h * A(t) / A(L))
            assert W / f == 1 + c * (x * x - 1) + 2 * P * (1 - 1 / x) - b * P * (
                x * x - 1
            )
    assert signs == {True, False}
    # Dropping the pulse test can reverse the release even with a tangential ray.
    m, lam = Q(1, 100), Q(1, 25)
    f = 1 - 2 * m - lam
    outer = 1 - m - 4 * lam
    assert 0 < outer < f and outer / (4 * f) < Q(1, 4) and m - lam < 0
    # Dropping the angular test leaves a short radial span with n=1.
    k = Q(11, 10)
    m = Q(1, 5)
    lam = 2 * m / (k * (k + 1))
    f = 1 - 2 * m - lam
    assert 0 < f == 1 - 2 * m / k - lam * k * k and 1 / k > Q(1, 2)
    assert (k - 1) / m == Q(1, 2)  # W is concave and bounded below by f.


def check():
    C = optical(Q(0))
    finite = optical(Q(3, 100))
    assert C > Q(2411, 1000) and finite > Q(213, 100)
    assert 2 * (Q(1, 3) + Q(1, 81)) > Q(11, 16)
    assert Q(1, 1) / (Q(297, 100) - Q(7, 3)) < Q(8, 5)
    controls()
    rows = enclosures()
    for key, windows in sorted(rows.items()):
        print("source, reverse", key, "contacts and issue count", windows)
        j = len(windows)
        n = [b - a + 1 for a, b, _ in windows]
        dense = [cost(x, False) for x in n]
        exact = sum(dense)
        error = sum(cost(x, True) for x in n)
        sparse = Q(2, 3) * sum(x - 1 for a, b, x in windows)
        for name, B, c in [
            ("exact", exact, C),
            ("error and angle", error, finite),
            ("destinations", sparse, C),
            ("equal intervals", j * max(dense), C),
        ]:
            k = 8 * j * c * LOW * B
            release = 18 * j * j * LOW * B
            print(
                name,
                "1000 B",
                int(B * 1000),
                "10 T",
                isqrt(int(100 * k)),
                "acceleration",
                int(release),
            )
        if key[0] == 10:
            assert (
                8 * j * C * LOW * exact > 209**2 and 18 * j * j * LOW * exact > 287000
            )
            assert (
                8 * j * finite * LOW * error > 177**2
                and 18 * j * j * LOW * error > 232000
            )
            assert (
                8 * j * C * LOW * sparse > 168**2 and 18 * j * j * LOW * sparse > 184000
            )
            assert 8 * j * j * C * LOW * max(dense) > 221**2
        else:
            assert 8 * j * C * LOW * exact > 150**2 and 18 * j * j * LOW * exact > 63000


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
