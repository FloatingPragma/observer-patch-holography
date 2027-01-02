"""Check both signs of the same affine comparison on ten settled books."""
from bisect import bisect_left
from gzip import decompress
from hashlib import sha256
from itertools import permutations
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
READERS = (0, 7, 8, 25, 32, 50, 151, 194, 200, 781)
# Archive digest, directed reports, witnesses, orientations, opposite pairs.
CASES = {
    1477: ("4ffda9777f253c31a2060d0c222cf298c971b7d7fffbac4b599d5dd091c6c3fb",
           69541, 38, 30, 3),
    20270131: ("efcb96b80418a2e94f691b64a16da7489a1555e23e282b6a3a5c2f61e4271882",
               69765, 48, 44, 6),
    613427: ("ba1598ada944fa82ad262f00de972b46268f0e984be00d058052dfa82b676fc2",
             69786, 45, 33, 5),
}


def reports(table):
    """Match each rise to a source close and its first receiving intake."""
    cuts = {int(u): values for u, values in table["cuts"].items()}
    assert set(cuts) == set(READERS)
    for ends in cuts.values():
        assert all(1 <= y-x <= 3 for x, y in zip([0]+ends, ends))
    marks = table["marks"]
    assert len(marks) == 90
    arrows = {}
    for u, v in permutations(READERS, 2):
        col = marks[f"{u}/{v}"]
        assert len(col) == len(cuts[v]) and col[0] >= 0 and col == sorted(col)
        starts, ends = [], []
        for i, m in enumerate(col):
            if m and (i == 0 or m > col[i-1]):
                starts.append(m)
                ends.append(cuts[v][i])
        assert set(starts) <= set(cuts[u])
        arrows[u, v] = starts, ends
    return arrows


def extend(arrows, route, limit, earlier):
    """Take the last strictly earlier origin, or the first at or after."""
    legs = []
    for u, v in zip(route, route[1:]):
        marks, closes = arrows[u, v]
        i = bisect_left(marks, limit) - int(earlier)
        if not 0 <= i < len(marks):
            return None
        legs.append((marks[i], closes[i]))
        limit = closes[i]
    return tuple(legs)


def witnesses(arrows, a, b, c):
    for k in arrows[a, c][0]:
        p = extend(arrows, (a, b, a, c, a), k, True)
        q = extend(arrows, (a, c, a, b, a), k, False)
        if p and q and p[-1][1] > q[-1][1]:
            yield p, q


def verify_order(table, triple, pair):
    """Check all inequalities directly on the raw books, without the scan."""
    a, b, c = triple
    p, q = pair
    assert len(p) == len(q) == 4
    first = []
    for seq, route in ((p, (a, b, a, c, a)), (q, (a, c, a, b, a))):
        for i, (origin, received) in enumerate(seq):
            u, v = route[i:i+2]
            assert origin in table["cuts"][str(u)]
            column = table["marks"][f"{u}/{v}"]
            k = column.index(origin)
            closes = table["cuts"][str(v)]
            assert received == closes[k]
            first.append(1 if k == 0 else closes[k-1]+1)
    assert p[0][0] < q[0][0]
    assert all(p[i+1][0] < first[i] for i in range(3))
    assert all(q[i][1] <= q[i+1][0] for i in range(3))
    assert q[-1][1] < first[3]


def switches(arrows, a, b, c):
    """Keep only returns carrying the very close at which the outward mark rose."""
    def replies(reader):
        back = dict(zip(*arrows[reader, a]))
        return {k: back[j] for k, j in zip(*arrows[a, reader]) if j in back}

    left, right = replies(b), replies(c)
    common = sorted(left.keys() & right.keys())
    counts = []
    for margin in range(1, 6):
        first = [left[k] < right[k] for k in common if abs(left[k]-right[k]) >= margin]
        counts.append(sum(p != q for p, q in zip(first, first[1:])))
    return len(common), counts


def audit(seed):
    digest, transfers, total, orientations, count = CASES[seed]
    path = (HERE if seed == 613427 else HERE.parent) / f"{seed}.json.gz"
    raw = decompress(path.read_bytes())
    assert sha256(raw).hexdigest() == digest
    data = json.loads(raw)
    assert data["tape"] != data["reverse"]
    table = data["readings"]
    arrows = reports(table)
    assert sum(len(k) for k, _ in arrows.values()) == transfers
    hits = {}
    for key in permutations(READERS, 3):
        for pair in witnesses(arrows, *key):
            verify_order(table, key, pair)
            hits.setdefault(key, []).append(pair)
    opposite = [(a, b, c) for a, b, c in hits if b < c and (a, c, b) in hits]
    assert (sum(map(len, hits.values())), len(hits), len(opposite)) == (total, orientations, count)
    if seed == 613427:
        assert switches(arrows, 50, 8, 32) == (630, [16, 16, 6, 4, 0])
        assert switches(arrows, 50, 7, 194) == (524, [30, 28, 21, 4, 0])
        assert switches(arrows, 32, 0, 781) == (216, [19, 19, 19, 2, 2])
        assert hits[0, 50, 151][0] == (
            ((2523, 2388), (2385, 2551), (2549, 1256), (1255, 2645)),
            ((2529, 1249), (1249, 2611), (2611, 2447), (2449, 2642)))
        assert hits[0, 151, 50][0] == (
            ((2495, 1241), (1240, 2591), (2588, 2432), (2430, 2614)),
            ((2498, 2370), (2370, 2529), (2529, 1249), (1249, 2611)))
    print(seed, total, orientations, opposite)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    for seed in CASES:
        audit(seed)
