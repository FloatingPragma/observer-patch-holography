"""An independent B gap and a three-pulse duration obstruction on donor 2124."""

from gzip import decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
A, B, C = 1122, 1229, 1608
# Donor, pulse, observer, initial and final receipt positions in the path,
# count of earlier postings. Each row records one consecutive receipt gap.
CASES = [
    (2124, 4, C, 463, 1301, 11),
    (2124, 4, A, 505, 563, 11),
    (2124, 16, A, 153, 925, 11),
    (2124, 16, B, 914, 916, 11),
    (2124, 23, B, 452, 682, 11),
    (2124, 23, C, 481, 505, 11),
    (732, 13, B, 72, 76, 20),
    (2124, 23, B, 120, 186, 20),
    (732, 23, B, 206, 208, 8),
]


X, Y = 381, 1360
GAPS = {
    (16, X): (318, 568, 574, 1244),
    (16, Y): (19, 39, 41, 159, 281, 283, 939, 1207, 1209),
    (23, X): (284, 286, 288, 832, 834, 836),
    (23, Y): (155, 157, 159, 533, 653, 655),
}
CASES.extend(
    (2124, j, u, a, b, 22) for (j, u), row in GAPS.items() for a, b in zip(row, row[1:])
)
CASES.extend(
    [
        (2124, 16, 381, 574, 1244, 34),
        (2124, 20, 381, 208, 220, 34),
        (2124, 16, 829, 1220, 1228, 34),
        (2124, 20, 829, 46, 256, 34),
    ]
)


def twenty(chains, w):
    from fractions import Fraction as Q

    for (pulse, u), points in GAPS.items():
        path = chains[2124][pulse - 1]
        assert tuple(i for i, v in enumerate(path) if v == u) == points
    gaps = {
        (j, u, a, b): key
        for (_, j, u, a, b, _), key in zip(CASES[9:-4], w[9:-4], strict=True)
    }
    pairs = [
        (X, 574, 1244, 286, 288),
        (Y, 939, 1207, 159, 533),
        (X, 318, 568, 288, 832),
        (Y, 283, 939, 653, 655),
    ]
    for u, a, b, c, d in pairs:
        p, q = gaps[16, u, a, b], gaps[23, u, c, d]
        assert p[3:] == q[3:] and len(p) == len(q) == 25
        assert (p[2:] == q[2:]) == (c != 653)
        assert (p[1:] == q[1:]) == (c != 653)
        assert (p == q) == (c not in (159, 653))
    assert 574 < 939 < 1207 < 1244 and 159 < 286 < 288 < 533
    assert 283 < 318 < 568 < 939 and 288 < 653 < 655 < 832
    assert w[-4][1:] == w[-3][1:] and w[-2][1:] == w[-1][1:]
    assert w[-4] == w[-3] and w[-2] != w[-1]
    assert 574 < 1220 < 1228 < 1244 and 46 < 208 < 220 < 256

    def witness(factor, memory, rows):
        table = {}
        readings = {}
        for pulse, earlier, later in rows:
            order = []
            for u, dates in [(X, earlier), (Y, later)]:
                points = GAPS[pulse, u]
                scale = factor if pulse == 23 and u == Y else 1
                order.extend((p, scale * t) for p, t in zip(points, dates, strict=True))
                for i, (start, end) in enumerate(zip(points, points[1:])):
                    key = (u, gaps[pulse, u, start, end][-(memory + 3) :])
                    duration = dates[i + 1] - dates[i]
                    assert table.setdefault(key, duration) == duration > 0
                    # Independent fixed transition standards for the two stations.
                    readings[pulse, u, start] = duration * (7 if u == X else 13)
            times = [v for _, v in sorted(order)]
            assert all(b > a for a, b in zip(times, times[1:]))

        changes = []
        for u, i, _, j, _ in pairs:
            changes.append(Q(readings[23, u, j], readings[16, u, i]))
        i, j, k, later = changes
        assert i / j < factor < k / later
        if memory == 20:
            assert i == j == k == 1 and later < 1 / factor
        for pulse, starts in [(16, (574, 939, 318, 283)), (23, (286, 159, 288, 653))]:
            i, j, k, last = (
                readings[pulse, u, h] for u, h in zip((X, Y, X, Y), starts, strict=True)
            )
            if pulse == 16:
                assert j * k < last * i
            else:
                assert j * k > last * i

    for n in (Q(1, 10**6), Q(2), Q(3), Q(111, 4), Q(10**9)):
        factor = 1 + 6 / n
        a = 4 + 12 / n
        witness(
            factor,
            20,
            [
                (
                    16,
                    [1, 1 + a, 2 + a, 5 + a + n],
                    [-5, -4, -3, -2, -1, 0, a + 3, a + 3 + n, a + 4 + n],
                ),
                (
                    23,
                    [1, 2, 5 + n, 5 + n + a, 6 + n + a, 9 + 2 * n + a],
                    [-2, -1, 0, n, n + 1, n + 2],
                ),
            ],
        )
    for t in (Q(1, 10**6), Q(1, 2), Q(1), Q(2), Q(10**9)):
        a = 4 + 2 * t
        b = 7 / t
        witness(
            t,
            22,
            [
                (
                    16,
                    [1, 1 + a, 2 + a, 6 + a],
                    [-5, -4, -3, -2, -1, 0, a + 3, a + 4, a + 5],
                ),
                (23, [1, 2, 6, 6 + a, 7 + a, 11 + a], [-2, -1, 0, b, b + 1, b + 2]),
            ],
        )
    print("Both rate families checked on every receipt of pulses 16 and 23.")


def response(chains):
    from collections import Counter

    h = run_path(str(HERE / "harmonic.py"))
    links, _, _ = h["R"]["pair_data"]()
    graph = h["graph"](links)
    coeff = h["coeff"]()
    for offset, lower, upper in [(0, 0.19785, 0.19787), (1, 0.14278, 0.14281)]:
        counts = Counter(
            u for path in chains[2124][15 + offset : 22 + offset] for u in path
        )
        potential = h["lift"](links, graph, coeff, {u: [counts[u]] for u in links})
        difference = potential[Y] - potential[X]
        assert lower + 0.000003 < difference < upper - 0.000003
        print("Pulse shift coefficient at offset", offset, difference)


def load(name, digest):
    raw = decompress((HERE / name).read_bytes())
    assert sha256(raw).hexdigest() == digest
    return json.loads(raw)


def words(chains, links, rev):
    # Read every contact identity from the pulse chains. The six low
    # opcodes distinguish doors and receipt slots. For these windows each
    # label mask was 31, as checked separately by --native.
    result = []
    for donor, n, u, t, h, m in CASES:
        tape = []
        slots = sorted(links[u], reverse=rev)
        for j, path in enumerate(chains[donor][:n], 1):
            for i, v in enumerate(path):
                if v != u:
                    continue
                if (j, i) == (n, t):
                    start = len(tape)
                tape.extend(
                    [251 + slots.index(path[i - 1]), 248 + links[u].index(path[i + 1])]
                )
        p = chains[donor][n - 1]
        assert p[t] == p[h] == u and t < h and u not in p[t + 1 : h]
        assert start >= m
        result.append(bytes(tape[start - m : start + 3]))
    return result


def native(chains, links, rev, expected):
    sys.path.insert(0, str(HERE.parents[2]))
    from continuation import reserve, advance_reserved
    from engine import Settlement
    from opening import prepare

    chain = run_path(str(HERE / "acquire_843.py"))["payment_chain"]
    opening = prepare(202, 0, stock=1, seed=1477, reverse_priority=rev)
    assert all(list(opening.near[u]) == row for u, row in links.items())
    for reverse in (False, True):
        clean = Settlement(opening).advance(reverse=reverse)
        assert clean.settled and not len(clean.tape)
        for donor, paths in chains.items():
            lab = reserve(clean, {donor: 8192, 843: 23})
            advance_reserved(lab, {donor: 8192}, reverse=reverse)
            assert lab.settled
            for j, path in enumerate(paths, 1):
                before = lab.credit + lab.debit
                advance_reserved(lab, {843: 1}, reverse=reverse)
                assert lab.settled and chain(lab, before) == path
                for (d, n, u, t, h, m), word in zip(CASES, expected, strict=True):
                    if (d, n) != (donor, j):
                        continue
                    i = int(before[u]) + 2 * path[:t].count(u)
                    assert lab.words(u)[i - m : i + 3].tobytes() == word
            assert not lab.remaining


def check(verify=False):
    chains = dict(
        load(
            "receiver_843.json.gz",
            "2d2756458b82c92cbca7a0caaf6a4c57965df3463c1a6e91d1f44d775ea04649",
        )
    )
    _, header, _, _ = load(
        "two_wells.json.gz",
        "d45b2658c7088be50d410b74fbd30f01304025f7f99a83450f2f90cfdd756a02",
    )
    links = {u: [x, y, z] for u, x, y, z, _ in header}
    response(chains)
    for rev in (False, True):
        w = words(chains, links, rev)
        for i, j in [(0, 1), (2, 3), (4, 5)]:
            d, n, u, t, h, _ = CASES[i]
            other, k, v, a, b, _ = CASES[j]
            assert d == other == 2124 and n == k and u != v and t < a < b < h
        assert w[0] == w[5] and w[1] == w[2] and w[3] == w[4]
        assert w[6][1:] == w[7][1:] and w[6][0] != w[7][0]
        assert w[8][1:] == w[7][-10:] and w[8][0] != w[7][-11]
        twenty(chains, w)
        if verify:
            native(chains, links, rev, w)
        print(
            "Descending",
            rev,
            "three matching gaps through eleven earlier signs, B control through nineteen.",
        )


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--native"]):
        raise SystemExit(
            "Enable assertions. --native also checks the original signed bytes."
        )
    check(bool(sys.argv[1:]))
