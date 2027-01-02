"""An independent clock test on matched receipts. See EQUAL_STOPS.md."""

from collections import Counter
from fractions import Fraction as Q
from gzip import decompress
from hashlib import sha256
from itertools import pairwise
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
C = run_path(str(HERE / "common_rates.py"))
A, B, W, F = 5170, 4720, 4300, 4097
RADII = {A: 21, B: 19, W: 17, F: 19}
# Release, observer, opening new credit from one, signed multiplier.
CERT = (
    (148, 5170, 1, 5),
    (148, 5170, 2, 5),
    (1148, 5170, 1, -8),
    (3506, 5170, 3, -3),
    (4300, 5170, 3, 5),
    (4724, 5170, 1, 3),
    (4724, 5170, 3, 3),
    (4724, 5170, 4, 5),
    (5166, 5170, 4, 15),
    (5166, 5170, 6, 15),
    (5397, 5170, 4, 31),
    (5401, 5170, 4, -15),
    (5401, 5170, 6, -15),
    (5632, 5170, 4, -31),
    (3506, 4720, 3, -5),
    (3506, 4720, 4, -5),
    (4724, 4720, 3, 64),
    (4724, 4720, 5, 59),
    (4941, 4720, 4, 7),
    (5172, 4720, 5, -35),
    (5172, 4720, 6, -35),
    (5397, 4720, 2, 7),
    (5397, 4720, 6, 38),
    (5403, 4720, 5, -29),
    (5403, 4720, 6, -29),
    (5632, 4720, 6, -31),
    (3506, 4300, 3, -2),
    (4511, 4300, 1, 56),
    (4511, 4300, 2, -8),
    (4724, 4300, 3, -62),
    (5172, 4300, 3, 35),
    (5397, 4300, 3, 6),
    (5401, 4300, 3, 15),
    (3506, 4097, 1, 10),
    (4300, 4097, 1, -5),
    (4724, 4097, 1, -5),
    (5166, 4097, 1, -15),
    (5397, 4097, 1, -44),
    (5403, 4097, 1, 29),
    (5632, 4097, 1, 31),
)


def read(file, digest):
    data = decompress((HERE / file).read_bytes())
    assert sha256(data).hexdigest() == digest
    return json.loads(data)


def check():
    paths = {p[0]: p for p in read("common_rates.json.gz", C["DIGEST"])}
    assert len(paths) == 520 and sum(map(len, paths.values())) == 229132
    _, links, _, book = C["N"]["read"]()
    assert [sum(book[v][3:]) for v in (A, B, W)] == [215, 329, 370]
    distances = {v: C["distances"](links, v) for v in RADII}

    def marks(h, u):
        return [i for i, v in enumerate(paths[h]) if i and v == u]

    def segment(h, u, j, k):
        m = marks(h, u)
        return paths[h][m[j - 1] + 1 : m[k - 1] + 1]

    def counts(h, u, j, k):
        steps = segment(h, u, j, k)
        by_radius = Counter(distances[u][v] for v in steps)
        assert max(by_radius) <= RADII[u]
        return [sum(by_radius[i] for i in range(r + 1)) for r in range(RADII[u] + 1)]

    def turns(h, u, j, k):
        p = paths[h]
        m = marks(h, u)
        return Counter(tuple(p[i - 1 : i + 2]) for i in range(m[j - 1], m[k - 1]))

    residual = Counter()
    c = {u: [0] * (r + 1) for u, r in RADII.items()}
    for h, u, j, t in CERT:
        for triple, n in turns(h, u, j, j + 1).items():
            residual[triple] += t * n
        for i, n in enumerate(counts(h, u, j, j + 1)):
            c[u][i] += n * t
    assert len(CERT) == 40 and not any(residual.values())
    used = {h for h, *_ in CERT}
    assert len(used) == 13
    assert not (used & {3142, 4093, 4085, 4501, 3892, 4513, 4947, 3894})
    assert all(not row[-1] and min(row) >= 0 for row in c.values())
    assert sum(abs(t) for *_, t in CERT) == 826
    assert [min(c[u][:-1]) for u in (A, B, W)] == [9, 6, 6]
    assert min(c[F][:17]) == 1 and c[F][17:] == [0, 0, 0]
    for u in RADII:
        assert (
            max(
                distances[u][v]
                for h, p in paths.items()
                for i, j in pairwise(marks(h, u))
                for v in p[i + 1 : j + 1]
            )
            == RADII[u]
        )
    assert sum(max(0, len(marks(h, u)) - 1) for h in paths for u in (A, B, W)) == 3414
    block = turns(4724, A, 3, 6)
    assert block == turns(4724, B, 3, 6) == turns(4724, W, 1, 4)
    assert block.total() == 100
    assert [len(segment(3142, B, j, j + 1)) for j in range(1, 6)] == [
        10,
        30,
        142,
        22,
        52,
    ]
    assert Q(len(segment(3142, B, 4, 6)), len(segment(3142, B, 3, 6))) == Q(74, 216)
    panels = read("relay_pair.json.gz", run_path(str(HERE / "relay_pair.py"))["DIGEST"])
    assert len(panels) == 2
    for panel in panels:
        rows = {h: {u: (bytes.fromhex(s), t) for u, s, t in obs} for h, obs in panel}
        assert len(rows) == 43
        matched = {h for h in rows if rows[h].get(W) == rows[3892][W]}
        assert len(matched) == 21 and used & matched == {3506, 4724}
        assert {4085, 4501, 3142, 4093, 3892, 3894} <= matched
        # Equal complete incoming packet before discard and same first sign.
        cases = [(3892, 4), (4513, 5), (4947, 6)]
        assert len({(rows[h][A][0][0], tuple(rows[h][A][1][0])) for h, j in cases}) == 1
        assert all(
            rows[h][A][1][0][0] == 5401 and len(rows[h][A][1][0]) == 14
            for h, j in cases
        )
        bright = run_path(str(HERE.parents[2] / "three_phase.py"))["bright"]
        for h, j in cases + [(4085, 5), (4501, 4)]:
            u = W if h in (4085, 4501) else A
            assert len(segment(h, u, 1, j)) == (338 if u == W else 108)
            raw = rows[h][u][0]
            assert sum(b % 8 >= 3 for b in raw) == len(marks(h, u))
            start = sum(book[u][3:]) + 1
            assert bright(start % 3, j - 1, 1, (start + j - 1) % 3)
        for h, k, first, last, strength in [
            (3142, 4093, (1, 3), (1, 4), Q(1, 2)),
            (4093, 3142, (3, 4), (3, 4), Q(8, 11)),
        ]:
            assert len(segment(h, W, *first)) == strength * len(segment(k, W, *last))
        for h, theta in [
            (3142, Q(66, 91)),
            (4093, Q(24, 25)),
            (3892, Q(53, 55)),
            (3894, Q(7, 32)),
        ]:
            assert Q(len(segment(h, W, 3, 4)), len(segment(h, W, 1, 4))) == theta

    def leverage(u, p, q):
        s, t = (counts(h, u, 1, j) for h, j in (p, q))
        assert s[-1] == t[-1]
        return max(
            Q(abs(x - y), a) for x, y, a in zip(s[:-1], t[:-1], c[u][:-1], strict=True)
        )

    assert leverage(W, (4085, 5), (4501, 4)) == Q(1, 7)
    assert [
        leverage(A, p, q)
        for p, q in [
            (cases[0], cases[1]),
            (cases[0], cases[2]),
            (cases[1], cases[2]),
        ]
    ] == [Q(10, 31), Q(10, 31), Q(1, 15)]
    print("Four stations, 40 terms, 13 releases. Equal durations, different sectors.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
