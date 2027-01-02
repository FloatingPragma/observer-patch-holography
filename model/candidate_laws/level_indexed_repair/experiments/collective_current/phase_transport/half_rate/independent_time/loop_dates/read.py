"""Date the same two signed loop counts at intake ends and at every U credit."""

from collections import Counter
from itertools import groupby, pairwise
from pathlib import Path
from runpy import run_path

# Reuse the archive, address correspondence and circuit orientations.
# The earlier reader serves only as a check at completed intakes.
J = run_path(str(Path(__file__).resolve().parents[1] / "joint_current.py"))
P, FACES = J["P"], J["R"]["FACES"]
U, FIRST, SECOND, EXTRA = 65180, 65157, 65171, 65183
SLOW = (1, 12, 54, 71, 84)


def compare(chart, books, stop):
    """Extend local prefixes until all matched predecessors inside the panel are in."""
    strip = bytes(b % 8 for b in range(256))
    words = {v: w.translate(strip) for v, w in books.items()}
    cursor, next_send, paid = Counter(), Counter(), Counter()

    def at(index):
        todo = [(U, index + 1)]
        while todo:
            v, end = todo.pop()
            while cursor[v] < end:
                i = cursor[v]
                cursor[v] += 1
                x = words[v][i]
                if x < 3:
                    paid[v, chart[v][0][x]] += 1
                    continue
                a = chart[v][1][x - 3]
                if a in books:
                    slot = chart[a][0].index(v)
                    j = words[a].index(slot, next_send[a, v])
                    next_send[a, v] = j + 1
                    assert books[a][j] // 8 == books[v][i] // 8
                    todo.append((a, j + 1))
        return tuple(
            sum(paid[a, b] - paid[b, a] for a, b in pairwise(face + face[:1]))
            for face in FACES
        )

    totals, ends, bits = {}, [], []
    for incoming, group in groupby(enumerate(words[U]), lambda p: p[1] >= 3):
        if not incoming:
            continue
        senders = []
        for j, op in group:
            senders.append(chart[U][1][op - 3])
            totals[len(totals) + 1] = at(j)
        expected = (FIRST, SECOND)[len(ends) % 2]
        assert sorted(senders) in ([expected], sorted((expected, EXTRA)))
        bits.append(int(EXTRA in senders))
        ends.append(len(totals))
        if len(ends) == stop * 2:
            break
    assert len(ends) == stop * 2
    dates = ends[7:]  # S4 baseline followed by P5, S5, ...
    flow = tuple(
        tuple(y - x for x, y in zip(totals[a], totals[b], strict=True))
        for a, b in pairwise(dates)
    )
    assert (tuple(bits[8:]), flow) == J["measure"](chart, books, stop)
    base = totals[dates[0]]
    q = [tuple(totals[t][i] - base[i] for i in (1, 5))
         for t in range(dates[0], dates[-1] + 1)]
    return bits[8:], dates, [(v[1], v[5]) for v in flow], q


def harmonics(q):
    """Absence of frequencies 1, 2 and 3 mod 6, checked on both axes."""
    axes = list(zip(*q[:6], strict=True))
    missing = (
        all(a - d == e - b == c - f for a, b, c, d, e, f in axes),
        all(a + d == b + e == c + f for a, b, c, d, e, f in axes),
        all(a + c + e == b + d + f for a, b, c, d, e, f in axes),
    )
    return tuple(i for i, absent in enumerate(missing, 1) if not absent)


def audit():
    for i, row in enumerate(((1,) * 6, (2, 1, -1, -2, -1, 1),
                             (2, -1, -1) * 2, (1, -1) * 3)):
        assert harmonics([(0, x) for x in row]) == ((i,) if i else ())
    panels = P["load"]()
    assert set(panels) == {f"{level}/{mount}/{flip}"
                           for level, mount in ((202, 0), (202, 1), (5, 0))
                           for flip in (0, 1)}
    for key, data in sorted(panels.items()):
        level, _, flip = map(int, key.split("/"))
        chart, address = J["layout"](level, flip)
        outcomes = Counter()
        for opening, raw in enumerate(P["trials"](data)):
            books = {v: raw[k] for v, k in address.items()}
            bits, dates, flow, q = compare(chart, books, 12 if level == 202 else 10)
            assert (bits[0] != bits[2]) == (opening in SLOW)
            if opening not in SLOW:
                if level == 202:
                    assert all(b == (-x, -y) for (x, y), b in pairwise(flow[:12]))
                continue
            s = 1 if opening in (1, 12) else -1
            cycle = [(s, 0), (0, s), (-s, 0), (0, -s)]
            assert flow[:4] == cycle and dates[0] == 12
            a, b, c, d = dates[1:5]
            assert (c - a, d - b) == (3, 3 - s)
            # Three different collinear values and a fourth off their line.
            h = 0 if s == 1 else 2
            assert len({x for x, y in q[h:h + 3]}) == 3
            assert len({y for x, y in q[h:h + 3]}) == 1
            assert any(y != q[h][1] for x, y in q[:7])
            mismatch = next((i + 12 for i in range(6, len(q)) if q[i] != q[i-6]), None)
            outcomes[mismatch] += 1
            if level == 202:
                assert dates[1:13] == [n + 6 * k for k in range(3)
                                      for n in ((14, 16, 17, 18) if s > 0 else
                                                (13, 14, 16, 18))]
                assert flow[:12] == cycle * 3
                assert harmonics(q) == (1, 2, 3)
                assert mismatch == (None if s > 0 else 33 + flip)
                if s > 0:
                    assert dates[-1] == 36
                if opening == 1:
                    print(key, "credits 12–18", q[:7])
            else:
                assert mismatch == (20 - flip if s > 0 else 23 + flip)
        print(key, "first failure of six-credit repeat", dict(outcomes))


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    audit()
