"""Parity at 10, the phase-work test and the release bound at 19."""

from collections import Counter
from fractions import Fraction as Q
from math import cos, pi, sin
from pathlib import Path
from runpy import run_path

S = run_path(str(Path(__file__).with_name("resets.py")))
F, E, T = S["F"], S["E"], S["T"]
BALANCES = {
    21: (92, 89),
    48: (77, 74),
    75: (62, 59),
    98: (49, 46),
    117: (38, 35),
    125: (34, 31),
    148: (21, 18),
    175: (6, 3),
}


def books():
    panel = T["load"](T["EX"] / "two_readings.json.gz", T["PANEL"])
    drives = T["load"](E["SKY"] / "drives.json.gz", T["DRIVES"])
    seen, books_by_priority, at_40 = Counter(), Counter(), set()
    for r, q in zip(panel, drives, strict=True):
        if r[2] != r[3]:
            continue
        w = T["decode"](r, q[3])
        seen[int(r[0])] += 1
        assert set(w) == {19, 8, 21, 38, 23, 10, 3, 40}
        books_by_priority[tuple(tuple(w[u]) for u in sorted(w))] += 1
        at_40.add(tuple(w[40]))
        path = (40, 23, 10)
        posts = E["read"](w[10])
        previous = 0
        parity = []
        ends = []
        for i in range(1, 22, 3):
            lo, hi = E["window"](w, path, i, i + 3)
            assert previous < lo < hi
            previous = hi
            for k in S["pairs"](w, path, i, i + 3):
                assert lo < k - 3 < k < hi
                a, b = posts[k - 4][0], posts[k - 1][0]
                assert BALANCES[k] == (a, b)
                ends.append(k)
                parity.append(b % 2 - a % 2)
        assert ends == list(BALANCES)
        assert parity == [1, -1, 1, -1, 1, 1, -1, 1]
        assert sum(parity[:4]) == 0 and sum(parity[4:]) == 2
        assert Q(sum(parity), sum(map(abs, parity))) == Q(1, 4)
    assert seen == {0: 72, 1: 72}
    assert sorted(books_by_priority.values()) == [72, 72]
    assert len(at_40) == 1
    print("Two distinct collections, seven trips and eight parity directions", seen)


def rotations():
    # Rational sine and cosine, hbar and instantaneous frequency set to one.
    for price in (Q(1, 100), Q(1, 2), Q(1), Q(2), Q(100)):
        co = (1 - price**2) / (1 + price**2)
        si = 2 * price / (1 + price**2)
        assert co**2 + si**2 == 1 and si > 0
        for p in (Q(1, 1000), Q(2, 5), Q(1, 2), Q(999, 1000)):
            v = p * (1 - p)
            # H=I-|V psi><V psi|. z=<HP>, in the frame of psi.
            re, im = v * (1 - co), -v * si
            e = 2 * re
            dp, work = -2 * im, 2 * (v - re)
            assert e == price * dp and work == (co / si) * dp
            assert e * (e + 2 * work) == dp**2
            assert e + (1 - co) * work - si * dp == 0
            # At arbitrary common gain the two quarter turns recover the ratio.
            for gain in (Q(1, 11), Q(17)):
                plus = gain * (work - dp)
                minus = gain * (work + dp)
                assert minus > plus
                assert (plus + minus) / (minus - plus) == co / si
                assert (7 * plus + minus <= 0) == (price >= Q(1, 2))
                assert (plus + minus <= 0) == (price >= 1)
                # A fixed phase on odd gives signed contributions, even if
                # the local intervals have different lengths.
                signs = [b % 2 - a % 2 for a, b in BALANCES.values()]
                diff = minus - plus
                assert sum(signs) * diff == 8 * diff / 4
                assert plus + minus == 2 * gain * work  # half turn
                for share in (Q(0), Q(1, 3), Q(1, 2), Q(1)):
                    # Only this fraction of the noncommuting term is enclosed.
                    contrast = share * diff
                    total = share * (plus + minus)
                    bound = share * price
                    assert (diff * bound + total) ** 2 == total**2 + contrast**2
                    assert diff * bound + total >= 0
                    if contrast * 2 >= diff and total * 4 <= 3 * contrast:
                        assert (4 * contrast - 2 * total) / (5 * diff) >= Q(1, 4)
                        assert bound >= Q(1, 4)
    print("Sharp phase prices and gain cancellation checked")


def local_clocks():
    # Durations and gains here are controls, never read from the service indices.
    durations = [Q(i, 2) for i in (1, 2, 4, 3, 7, 8, 6, 5)]
    for error in (Q(0), Q(1, 10000)):
        changes = [1 - 2 * error * (i % 2) for i in range(8)]
        for b in (Q(5), Q(7, 3)):
            contrasts = [2 * b * d / t for d, t in zip(changes, durations, strict=True)]
            for i, a in enumerate(contrasts):
                for j, c in enumerate(contrasts):
                    ratio = durations[i] / durations[j]
                    assert (1 - 2 * error) * c / a <= ratio <= c / a / (1 - 2 * error)
            if not error:
                assert contrasts[0] == 2 * contrasts[1]
    # Unweighted means of unequal intervals can even reverse the work sign.
    work = [Q(-1), Q(3, 2)]
    assert sum(work) > 0 and sum(work[i] / durations[i] for i in range(2)) < 0


def hidden_switches():
    # Numerical cross-check of the analytic control at r equally spaced arcs.
    # Each half-turn eliminates the real coherence in its own mean energy test.
    for r in (2, 3, 7, 20, 64):
        step = pi / (2 * r)
        e = sin(step / 2) ** 2
        work = 0.0
        for j in range(r):
            a = (j + 0.5) * step
            u, v = sin(a) ** 2, cos(a) ** 2
            odd = (1 - e) * u + e * v
            split = (1 - odd) * u + odd * v
            work += pi * (split - e)
        assert abs(work - pi * r * cos(step) / 4) < 1e-12
        assert work > r / 2 and r * pi * e < 2 / r
    print("Rapid control makes excitation small and unread work large")


def limits():
    for loss, error, price, tenths, floor in (
        (Q(0), Q(0), Q(1), 328, 7056),
        (Q(3, 100), Q(1, 10000), Q(1, 2), 218, 3527),
        (Q(3, 100), Q(1, 10000), Q(1, 4), 154, 1763),
    ):
        optical = F["optical"](loss)
        action = 8 * (1 - 2 * error) * price
        assert 8 * 7 * optical * action > Q(tenths, 10) ** 2
        assert 18 * 7**2 * action >= floor
        lo = (2 - 10 * error) / (8 - 10 * error)
        hi = (2 + 6 * error) / (8 - 6 * error)
        assert Q(2499, 10000) < lo <= Q(1, 4) <= hi < Q(2501, 10000)
        print(
            "Action, time in tenths, release floor and ratio",
            action,
            tenths,
            floor,
            lo,
            hi,
        )


def check():
    books()
    rotations()
    local_clocks()
    hidden_switches()
    limits()


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
