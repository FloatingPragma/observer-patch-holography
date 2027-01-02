"""Direct payment inequalities for contact clocks. See NEIGHBOUR_CLOCKS.md."""

from gzip import decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
C = run_path(str(HERE / "common_rates.py"))
A, B, U, V = 5170, 4720, 4509, 4505

# Multiplicity, release, two receipts at the first observer, two at the second.
# First i precedes second j, first s follows second t.
SIGN = (
    (46473, 3142, 3, 4, 2, 4),
    (17903, 4501, 6, 1, 6, 1),
    (176, 4716, 6, 2, 6, 1),
    (7438, 4947, 3, 7, 2, 7),
)
RATIO = (
    (15, 3321, 1, 5, 1, 6),
    (60, 3323, 1, 5, 1, 6),
    (26, 4511, 7, 2, 7, 3),
    (104, 5638, 4, 2, 4, 3),
)
LAG = ((836, 5401, 1, 5, 1, 6), (3080, 5632, 7, 5, 7, 6))
CHOICE = {3142: 425, 4949: 448, 3697: -179, 4728: -791}


def readings(paths, links, u):
    d = C["distances"](links, u)
    assert max(d.values()) <= 100
    return {h: C["readings"](p, u, d) for h, p in paths.items()}


def bound(left, right, cert, target, *, direct=True):
    """Return the two smallest residuals across all single ball coefficients."""
    a, b = [0] * 101, [0] * 101
    for weight, h, i, s, j, t in cert:
        assert weight > 0
        x, y = left[h], right[h]
        p, q = list(x), list(y)
        lo, hi = q[j - 1] - p[i - 1], p[s - 1] - q[t - 1]
        assert lo > 0 and hi > 0
        if direct:
            assert lo == hi == 1
        for r in range(101):
            a[r] += weight * (x[p[s - 1]][r] - x[p[i - 1]][r])
            b[r] += weight * (y[q[j - 1]][r] - y[q[t - 1]][r])
    assert len(target) == 101
    if direct:
        return min(v - w for v, w in zip(target, a)), -max(b)
    return -max(a), min(v - w for v, w in zip(target, b))


def check_inputs(paths, book):
    raw = decompress((HERE / "relay_pair.json.gz").read_bytes())
    assert sha256(raw).hexdigest() == run_path(str(HERE / "relay_pair.py"))["DIGEST"]
    panels = json.loads(raw)
    assert len(panels) == 2
    for panel in panels:
        trials = {
            h: {u: (word, packets) for u, word, packets in words} for h, words in panel
        }
        for h, k, workers in (
            (3142, 5873, (B, V, 4947, 4726)),
            (4949, 4728, (B, U)),
            (3892, 3894, (B, 4300)),
        ):
            for u in workers:
                assert u not in (h, k)
                assert trials[h][u] == trials[k][u]
                for g in (h, k):
                    payers = [a for a, b in zip(paths[g], paths[g][1:]) if b == u]
                    assert payers == [packet[0] for packet in trials[g][u][1]]
        assert trials[3142][U] != trials[5873][U]
    workers = (A, B, U, V, 4947, 4726)
    assert [sum(book[u][3:]) for u in workers] == [215, 329, 345, 367, 228, 277]


def check():
    raw = decompress((HERE / "common_rates.json.gz").read_bytes())
    assert sha256(raw).hexdigest() == C["DIGEST"]
    paths = {p[0]: p for p in json.loads(raw)}
    assert len(paths) == 520 and sum(map(len, paths.values())) == 229132
    _, links, _, book = C["N"]["read"]()
    check_inputs(paths, book)
    a, b, u, v = [readings(paths, links, x) for x in (A, B, U, V)]
    assert U in links[B] and V in links[B]

    def span(h, start, end):
        w = list(b[h].values())
        return [z - y for y, z in zip(w[start - 1], w[end - 1])]

    def P(h):
        return span(h, 3, 4)

    def Q(h):
        return span(h, 4, 6)

    def width(left, right, w, z):
        return min(C["window"](left[h], right[h], w, z) for h in paths)

    # A new radial profile is allowed on each of these two releases.
    assert sum(book[4300][3:]) == 370
    for h, positions, marks in (
        (3892, [56, 58, 60, 166, 168], [8, 18, 52, 86, 106, 162]),
        (3894, [2, 50, 52, 66, 154], [6, 16, 46, 70, 98, 150]),
    ):
        assert [j for j, u0 in enumerate(paths[h]) if u0 == 4300] == positions
        assert list(b[h]) == marks
        i, _, j, k, _ = positions
        w, _, x, y, _, z = marks
        if h == 3892:
            assert x < i < j < y < z < k
            assert min(t - 2 * s for s, t in zip(P(h), Q(h))) == 0
        else:
            assert i < w < x < j < k < y
            assert min(8 * t - 13 * s for s, t in zip(P(h), span(h, 1, 3))) == 0
    assert 5 * 57**2 < 9 * 43**2 and 13 * 5 * 43**2 > 9 * 4 * 57**2
    print(
        "4300 requires a ratio change above 13/4 with independent profiles on each copy."
    )

    # Contact at both ends of each comparison. The sign needs no A readings.
    p = {h: P(h) for h in CHOICE}
    S = [sum(w * p[h][r] for h, w in CHOICE.items()) for r in range(101)]
    T = [sum(abs(w) * p[h][r] for h, w in CHOICE.items()) for r in range(101)]
    assert min(T) > 0 and max(S[:14]) < 0
    assert bound(b, u, SIGN, [125 * s - t for s, t in zip(S, T)]) == (2, 2)
    assert width(b, u, {7: 4, 14: 301}, {13: 307}) == 66
    short = {1: 6297, 2: 2110, 5: 1086, 6: 5136}
    assert width(a, b, {7: 7509}, short) == 20488
    assert sum(z * S[r] for r, z in short.items()) == -3418841
    print("4509 and 4720 force 125S > T. Minimum reach at 4720 is 14 on this pair.")

    # Neither test release enters any calibration comparison.
    assert {row[1] for row in RATIO}.isdisjoint({5873, *CHOICE})
    assert bound(b, v, RATIO, [30 * x - 50 * y for x, y in zip(P(3142), P(5873))]) == (
        5,
        12,
    )
    assert min(37 * y - 31 * x for x, y in zip(Q(3142), Q(5873))) == 0
    for other in (4947, 4726):
        for h in (3142, 5873):
            stamps_b = list(b[h])
            i, j, k = stamps_b[2], stamps_b[3], stamps_b[5]
            stamps = [n for n, w in enumerate(paths[h]) if w == other]
            x, y, z = stamps[1], stamps[2], stamps[4]
            assert x < i < j < y < z < k if h == 3142 else i < x < y < j < k < z
    print(
        "At 4947 and 4726 the two local ratios must differ by a factor above 155/111."
    )

    # Four increments each measured within four percent.
    assert 50 * 13**2 < 59 * 12**2
    assert 155 * 50 * 12**2 > 59 * 111 * 13**2

    # Sharp bound even with just the original A and B. No radial reading at U.
    lag = [12820 * x - 13679 * y for x, y in zip(P(4949), P(4728))]
    assert bound(a, b, LAG, lag, direct=False) == (0, 0)
    wa, wb = {8: 18901, 11: 69}, {5: 21700, 6: 588}
    assert width(a, b, wa, wb) == 0
    assert sum(z * lag[r] for r, z in wb.items()) == 0
    assert width(a, b, {15: 1}, {15: 1}) == 3
    for h in (4949, 4728):
        i, j = list(b[h])[2:4]
        x, _, z = list(u[h])[1:4]
        assert x == i + 1 and j == z + 1
    print("Sharp lower ratio 13679/12820 for 4949 over 4728 on 5170 and 4720.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
