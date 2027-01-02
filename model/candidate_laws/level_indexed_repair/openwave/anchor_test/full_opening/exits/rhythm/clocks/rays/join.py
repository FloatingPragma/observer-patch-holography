"""Repeat the switched releases and check report increments, ages and contiguous cuts."""

from fractions import Fraction as Q
from gzip import decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path


HERE = Path(__file__).resolve().parent
A = run_path(str(HERE / "transfer.py"))
R = A["R"]
D = R["D"]
PATH = A["PATHS"][0]
MID = 2400
END = 4800
PERIOD = (357, 336)


def replay(slots, h, lane, high_first, pages_native, known, digest):
    held = sha256()
    h = h.copy()
    q = [14400 * int(v in (0, 2, 4, 10)) for v in range(38)] + [0]
    pages = [bytearray() for v in range(38)]
    n = 0
    while n < END:
        paid = set()
        for u in range(lane, 38, 2):
            for _ in range(min(3, q[u])):
                v = D[u][h[u]]
                pages[u].append(248 + h[u])
                h[u] = (h[u] + 1) % 3
                q[u] -= 1
                if v == 38:
                    q[v] += 1
                else:
                    paid.add((u, v))
        lane ^= 1
        for v in range(lane, 38, 2):
            for j, u in enumerate(slots[v]):
                if (u, v) in paid:
                    q[v] += 1
                    pages[v].append(251 + j)
        sample = [row[len(w)] for row, w in zip(known, pages, strict=True)]
        held.update(json.dumps(sample, separators=(",", ":")).encode())
        if lane == 1:
            n += 1
            assert all((0, v) in paid for v in (3, 5, 11))
            if (n <= MID) == high_first and (3 * n % 16) < 3:
                for v in (3, 5, 11):
                    q[v] += 1
    assert sum(q) == 14400 * 4 + 3 * 450
    assert pages_native == {str(v): w.hex() for v, w in enumerate(pages)}
    assert held.hexdigest() == digest


def ages(m, j):
    """Postings since each last strict increase, just before j."""
    return tuple(
        next(i for i in range(j - 1) if m[j - 1 - i][z] != m[j - 2 - i][z])
        for z in (0, 1)
    )


def segment(g, m, v, start, r):
    a, b = m[start - 1]
    word = g.rows[v][start - 1 : r - 1]
    inc = tuple((x - a, y - b) for x, y in m[start:r])
    return word, inc, ages(m, start), ages(m, r)


def at(g, n, path=PATH):
    return g.via(g.sent[1][2][n - 1], path)


REPORTS = ((849, 849), (897, 834))


def repeats(g, known, start, high):
    """Six intervals at every relay on each outward path."""
    for route in A["PATHS"]:
        for length in range(1, len(route) + 1):
            path = route[:length]
            v = path[-1]
            idx = [at(g, start + t * PERIOD[high], path) for t in range(7)]
            spans = [
                segment(g, known[v], v, start, r) for start, r in zip(idx, idx[1:])
            ]
            assert len(set(spans)) == 1
            word, adv, left, right = spans[0]
            assert left == right and adv[-1] == REPORTS[high]
            if v == 32:
                assert [word.count(z) for z in range(248, 253)] == [126] * 3 + [189] * 2


def crossing(g, known, high_first):
    """Twelve adjacent intervals, including the transition at the shared cut."""
    h1, h2 = PERIOD[high_first], PERIOD[not high_first]
    launches = [2406 - i * h1 for i in range(6, 0, -1)] + [
        2406 + i * h2 for i in range(7)
    ]
    cuts = [at(g, n) for n in launches]
    spans = [segment(g, known[32], 32, start, r) for start, r in zip(cuts, cuts[1:])]
    for i in (5, 6):
        word = spans[i][0]
        assert [word.count(z) for z in range(248, 253)] == [126] * 3 + [189] * 2
    if not high_first:
        early = segment(g, known[32], 32, at(g, MID), at(g, MID + 336))
        assert len(early[0]) == 752 and early[1][-1] == (893, 830)
        assert spans[5][1][-1] == (849, 849)
        assert spans[6][1][-1] == (897, 833)
        return
    assert cuts == [875 + 756 * i for i in range(13)]
    assert known[32][5410] == (6419, 5969)
    for i, (word, adv, left, right) in enumerate(spans):
        assert left == right == (1, 1)
        assert adv[-1] == REPORTS[i < 6]
        assert A["source"](adv[-1]) == (PERIOD[i < 6], 63 if i < 6 else 0)
        assert word == spans[0 if i < 6 else 7][0]
        if i != 6:
            assert adv == spans[0 if i < 6 else 7][1]
    assert spans[5][0] != spans[6][0]
    changed, normal = spans[6][1], spans[7][1]
    assert changed[:4] == ((0, 1), (0, 1), (4, 4), (4, 4))
    assert normal[:4] == ((0, 2), (0, 2), (4, 2), (4, 2))
    assert changed[4:] == normal[4:]
    both = A["sub"](known[32][cuts[-1] - 1], known[32][cuts[0] - 1])
    assert A["source"](both) == (6 * (336 + 357), 6 * 63)


def shared_join(g, known, flip, high_first):
    """Scan the central launches using just lengths and advances, then check every type."""
    paths = ((1,), *A["PATHS"])
    common = set(range(2360, 2441))
    for path in paths:
        v = path[-1]
        for n in sorted(common):
            for high in (True, False):
                h = PERIOD[high]
                p, q = A["table"](h, 63 if high else 0)
                a, b = (n - h, n) if high == high_first else (n, n + h)
                i, j = at(g, a, path), at(g, b, path)
                if (
                    j - i != {1: 6 * h, 32: 12 * p, 33: 12 * q}[v]
                    or A["sub"](known[v][j - 1], known[v][i - 1]) != REPORTS[high]
                ):
                    common.remove(n)
                    break
    assert common == ({2404} if flip and high_first else set())
    if not common:
        return
    n = next(iter(common))
    pts = [n - i * 336 for i in range(6, 0, -1)] + [n + i * 357 for i in range(7)]
    for path in paths:
        v = path[-1]
        cuts = [at(g, j, path) for j in pts]
        for i, (left, right) in enumerate(zip(cuts, cuts[1:])):
            word, changes, age0, age1 = segment(g, known[v], v, left, right)
            high = i < 6
            h = PERIOD[high]
            p, q = A["table"](h, 63 if high else 0)
            size = q if v == 33 else p
            counts = [word.count(k) for k in range(248, 254)]
            assert counts == (
                [h] * 6 if v == 1 else [2 * size] * 3 + [3 * size] * 2 + [0]
            )
            assert changes[-1] == REPORTS[high]
            if v == 32 and i == 6:
                assert (age0, age1) == ((2, 3), (1, 1))
    print("Shared central launch", n, "at 1, 32 and 33. Twelve blocks checked at each.")


def mixed_rate_bounds():
    from math import isqrt

    def estimate(slope):
        z = 1 + slope * Q(3, 16)
        d = 10**10
        root = isqrt(z.numerator * d * d // z.denominator)
        assert Q(root, d) ** 2 < z < Q(root + 1, d) ** 2
        return [
            ((1 + Q(16, 33) * (Q(j, d) - 1)) ** 2 - 1) / slope for j in (root, root + 1)
        ]

    a, b = estimate(Q(1, 3))
    c, d = estimate(Q(16, 65))
    assert Q(181, 10**6) < c - b < d - a < Q(182, 10**6)


def check():
    mixed_rate_bounds()
    raw = decompress((HERE / "join.json.gz").read_bytes())
    assert (
        sha256(raw).hexdigest()
        == "415039160aa5966ce763e0ba8e0b09bd5bab30ec88bc8a8c373a4b04b536b4f5"
    )
    for flip, (priority, cold, panel) in zip(
        (False, True), json.loads(raw), strict=True
    ):
        assert flip is priority
        slots, h, lane = R["X"]["initial"](1744, flip, cold)
        for high_first, (hi, pages, digest) in zip((False, True), panel, strict=True):
            assert high_first is hi
            g = A["C"]["Books"](slots, pages)
            known = A["reports"](g, slots)
            replay(slots, h, lane, hi, pages, known, digest)
            repeats(g, known, 100, hi)
            repeats(g, known, 2500, not hi)
            crossing(g, known, hi)
            shared_join(g, known, flip, hi)
            print(
                "Descending",
                flip,
                "high first",
                hi,
                "signed pages, held marks, ages and joins checked.",
            )
    # The pooled value divided by the sum is sqrt(66)/(4+sqrt(17)).
    # Compare its excess to 114 and 115 parts per million by squaring.
    for j in (114, 115):
        x = Q(10**6 + j, 10**6)
        assert 66 / x**2 > 33
        if j == 114:
            assert (66 / x**2 - 33) ** 2 > 64 * 17
        else:
            assert (66 / x**2 - 33) ** 2 < 64 * 17
    assert 32**2 < 8**2 * 17 < 33**2
    assert Q(98954, 1000) ** 2 < 24**2 * 17 < Q(98955, 1000) ** 2
    assert 24**2 * 17 < (100 - Q(1, 4)) ** 2 and 6 * 17 - Q(1, 4) > 101


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
