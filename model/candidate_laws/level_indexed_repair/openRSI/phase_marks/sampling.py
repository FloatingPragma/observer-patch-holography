"""An unequal-duration lottery on the enclosed flips at 10. Rational certificates."""

from fractions import Fraction as Q
from pathlib import Path
from runpy import run_path

R = run_path(str(Path(__file__).with_name("resets.py")))
F = R["F"]
E, T = F["E"], F["T"]


def measured():
    panel = T["load"](T["EX"] / "two_readings.json.gz", T["PANEL"])
    drives = T["load"](E["SKY"] / "drives.json.gz", T["DRIVES"])
    counts = [0, 0]
    for r, q in zip(panel, drives, strict=True):
        if r[2] != r[3]:
            continue
        w = T["decode"](r, q[3])
        posted = E["read"](w[10])
        ends = tuple(
            k for j in range(1, 22, 3) for k in R["pairs"](w, (40, 23, 10), j, j + 3)
        )
        assert ends == (21, 48, 75, 98, 117, 125, 148, 175)
        assert all(x < y - 3 for x, y in zip(ends, ends[1:]))
        changes = tuple(posted[k - 1][0] % 2 - posted[k - 4][0] % 2 for k in ends)
        assert changes == (1, -1, 1, -1, 1, 1, -1, 1)
        assert sum(map(abs, changes)) == 8 and sum(changes) == 2
        counts[int(r[0])] += 1
    assert counts == [72, 72]
    print("Both priorities", counts, "absolute and signed changes", 8, 2)


def rotation():
    # At a given angle the instantaneous phase basis has input (c,s).
    # Use units hbar*theta'=1. Test positive rank one, the real parts
    # after stripping the two phase velocities, and both energies.
    for t in (Q(1, 15), Q(1, 3), Q(2, 3), Q(9, 10)):
        c, s = (1 - t * t) / (1 + t * t), 2 * t / (1 + t * t)
        assert c * c + s * s == 1
        for b in (Q(1, 4), Q(1, 2), Q(1), Q(2), Q(7)):
            a = (b + 1 / b) / 2
            v = (1 / b - b) / 2
            x, y = a * s / c, a * c / s
            assert x > 0 and x * y == v * v + 1
            assert x * c + v * s == s / b and y * s + v * c == c / b
            base = x * c * c + y * s * s
            e, r = base + 2 * v * c * s, base - 2 * v * c * s
            assert e == 2 * c * s / b and r == 2 * c * s * b
            assert (2 * c * s) ** 2 == e * r


def mean_control():
    # Same ratio bound in both intervals. The mean energy is one, split
    # equally between the two density regions of unequal length.
    shifts = []
    durations = []
    for m, u in ((Q(1, 3), Q(9, 8)), (Q(2, 3), Q(37, 40))):
        high = 4 * m
        low_time = (high - 1) / (high - m)
        weights = (low_time, 1 - low_time)
        densities = (m, high)
        pieces = list(zip(weights, densities, strict=True))
        assert sum(t * w for t, w in pieces) == 1
        E = [1 / (2 * t) for t in weights]
        b = [2 * m * u / w for w in densities]
        assert sum(t * e for t, e in zip(weights, E, strict=True)) == 1
        slope = sum(x / 2 for x in b)
        durations.append(1 / slope)
        assert durations[-1] == 4 / (5 * u)
        change = sum(w * (x * x - 1) / 2 for w, x in zip(densities, b, strict=True))
        assert change == (m + high) * (u * u - 1) / 2
        shifts.append(change)
    assert sum(shifts) < 0 and sum(durations) < Q(8, 5)
    assert 2 * shifts[0] + shifts[1] > 0


def prices():
    # For a ratio of four the normalized extremizer is 2/5 or 8/5.
    for root in map(Q, (1, 2, 3, 10, 100)):
        k = root**2
        w = (2 / (1 + k), 2 * k / (1 + k))
        K = (1 + k) / (2 * root)
        assert sum(w) == 2 and sum(1 / x for x in w) / 2 == K * K
        ratio = [1 / (K * x) for x in w]
        assert sum(x * b * b for x, b in zip(w, ratio, strict=True)) == 2
        assert sum(ratio) / 2 == K
        # A density gap admits flips with arbitrarily small total action.
        assert K >= root / 2
    # Uniform within each of two unequal intervals. q=(1,8)/9.
    q = (Q(1, 9), Q(8, 9))
    assert sum(p / x**2 for p, x in zip(q, (1, 2), strict=True)) == Q(1, 3)
    # Scale lengths (1,2) by 1/sqrt(3) for a sharp sum sqrt(3).
    assert 3 * 3 * Q(1, 3) == 3
    C = F["optical"](Q(0))
    assert C > Q(2411, 1000)
    for loss, time, g in ((Q(1), 328, 7056), (Q(4, 5), 293, Q(28224, 5))):
        n = 8 * loss
        assert 8 * 7 * C * n > Q(time, 10) ** 2
        assert 18 * 49 * n == g
        print("Effective changes", n, "lower tenths of T", time, "release", g)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    measured()
    rotation()
    mean_control()
    prices()
