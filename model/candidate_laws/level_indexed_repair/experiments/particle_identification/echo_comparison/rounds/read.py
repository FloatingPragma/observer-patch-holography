"""Test the seven-report bound before unmasking the last incoming direction."""
from bisect import bisect_left
from collections import Counter
from gzip import decompress
from hashlib import sha256
from itertools import permutations
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
HOMES = (0, 7, 25, 8, 50, 32, 194, 200, 151, 781)


def indices(table):
    # Each index identifies a local intake. Zero is a missing report.
    cuts = {u: [0, *table["cuts"][str(u)]] for u in HOMES}
    before, exact, after = {}, {}, {}
    for u, v in permutations(HOMES, 2):
        col = table["marks"][f"{u}/{v}"]
        assert len(col) == len(cuts[v])-1 and col == sorted(col)
        displayed = [0]*len(cuts[u])
        for j, k in enumerate(col, 1):
            if k and (j == 1 or k > col[j-2]):
                i = bisect_left(cuts[u], k)
                assert cuts[u][i] == k
                displayed[i] = (i, j)
        exact[u, v] = displayed
        prev, nxt = [0]*len(displayed), [0]*len(displayed)
        for i in range(1, len(displayed)):
            prev[i] = displayed[i-1] or prev[i-1]
        for i in reversed(range(1, len(displayed))):
            nxt[i] = displayed[i] or (nxt[i+1] if i+1 < len(nxt) else 0)
        before[u, v], after[u, v] = prev, nxt
    return cuts, before, exact, after


def proposals(cuts, before, exact, after, a, b, c):
    # Read only the specified P2 cell in the B to A column.
    for i in range(1, len(cuts[a])):
        p = before[a,b][i]
        x = after[a,c][i]
        y = x and after[c,a][x[1]]
        z = y and after[a,b][y[1]]
        if not p or not z:
            continue
        for delta in (1, 2):
            j = p[1]-delta
            if not 0 < j < z[1]:
                continue
            r = exact[b,a][j]
            s = r and before[a,c][r[1]]
            t = s and before[c,a][s[1]]
            if t and r[1] < t[1]:
                yield i, delta, (p,r,s,t,x,y,z)


def scan(table):
    cuts, before, exact, after = indices(table)
    counts = Counter()
    hits = []
    for a,b,c in permutations(HOMES, 3):
        for i,delta,seven in proposals(cuts, before, exact, after, a,b,c):
            counts["tested"] += 1
            # Reveal where B's specified mark or a higher one reaches A.
            q = after[b,a][seven[-1][1]]
            if not q:
                counts["unseen"] += 1
            elif q[1] < seven[3][1]:
                counts["violations"] += 1
                pairs = ((a,b),(b,a),(a,c),(c,a),(a,c),(c,a),(a,b),(b,a))
                legs = tuple((u,v,cuts[u][r],cuts[v][s])
                             for (u,v),(r,s) in zip(pairs, (*seven,q), strict=True))
                hits.append((a,b,c,i,legs,delta))
    return counts, hits


# Digests of decompressed, sorted JSON. Native replay also checks the input tapes.
CASES = {
    20270131: ("efcb96b80418a2e94f691b64a16da7489a1555e23e282b6a3a5c2f61e4271882",
               (1029207, 336, 62, 50, 5, 2, 1)),
    1477: ("4ffda9777f253c31a2060d0c222cf298c971b7d7fffbac4b599d5dd091c6c3fb",
           (1035258, 295, 50, 40, 8, 1, 0)),
}


def check_reports(table, traces, legs):
    # Direct checks on the raw local columns, independent of proposal indexing.
    first = []
    for u, v, k, j in legs:
        assert k in table["cuts"][str(u)]
        column = table["marks"][f"{u}/{v}"]
        ends = table["cuts"][str(v)]
        n = column.index(k)
        assert ends[n] == j
        first.append(ends[n-1]+1 if n else 1)
        lo, hi, senders, path = traces[u, v, k, j]
        assert 1 <= lo <= len(path) <= hi
        assert path[0][:3] == [u, k, k] and path[-1][0] in senders
        assert path[-1][3] == v and first[-1] <= path[-1][4] <= j
        for (x, got, sent, y, arrival), step in zip(path, path[1:]):
            assert got <= sent and (y, arrival) == tuple(step[:2])
        assert path[-1][1] <= path[-1][2]
    sent = [t[2] for t in legs]
    end = [t[3] for t in legs]
    # P starts earlier, finishes later, and each inner join overlaps.
    # Q has the reverse inequality at its three inner joins.
    assert sent[0] < sent[4] and end[7] < first[3]
    assert all(sent[i+1] < first[i] for i in (0, 1, 2))
    assert all(end[i] <= sent[i+1] for i in (4, 5, 6))
    assert all(legs[i][:2] == legs[i ^ 6][:2] for i in range(4))
    # A's first B report at or above the Q3 target, even if it skips a credit.
    a, b = legs[0][:2]
    column = table["marks"][f"{b}/{a}"]
    assert table["cuts"][str(a)][bisect_left(column, end[6])] == end[7]
    gaps = ((sent[0]+1, sent[4]), (sent[2]+1, first[1]),
            (end[5], sent[6]), (end[7], first[3]))
    assert all(i <= j for i, j in gaps)
    return first == end, [(i, j) for i, j in gaps if i < j]


def same_route(steps):
    # Compare entire directed paths, including the two neighbours of each relay.
    paths = [[(s[0], s[3]) for s in p] for p in steps]
    return all(paths[i] == paths[i ^ 6] for i in range(4))


def enclosed(steps):
    # Ordinary first suppliers on the 200,151,32 hit.
    assert same_route(steps)
    assert [len(r) for r in steps] == [3, 3, 8, 8, 8, 8, 3, 3]
    # P2's launch and P1's arrival form a direct echo. So do P4 and P3.
    for i, (u, k, v, j, t, n) in enumerate(((151,1069,144,1164,1164,1070),
                                            (32,1832,385,1792,1793,1834))):
        assert steps[2*i+1][0] == [u, k, k, v, j]
        x, _, sent, y, got = steps[2*i][-1]
        assert (x, sent, y, got) == (v, t, u, n) and j <= t
    # Even independently variable flights leave these counts after cancellation.
    assert (sum(map(len, steps[4:])), sum(map(len, steps[:4]))-4) == (22, 18)


def audit(seed):
    digest, expected = CASES[seed]
    raw = decompress((HERE / f"{seed}.json.gz").read_bytes())
    assert sha256(raw).hexdigest() == digest
    panel = json.loads(raw)
    assert panel["tape"] != panel["reverse"]
    table = panel["readings"]
    assert len(table["marks"]) == 90
    for ends in table["cuts"].values():
        assert all(1 <= j-i <= 3 for i, j in zip([0]+ends, ends))
    counts, hits = scan(table)
    traces = {tuple(row[:4]): row[4:] for row in panel["traces"]}
    assert len(traces) == len(panel["traces"])
    assert traces.keys() == {leg for hit in hits for leg in hit[4]}
    unique = {legs for a, b, c, i, legs, d in hits}
    single = fewer = repeated = 0
    for legs in sorted(unique):
        exact, spans = check_reports(table, traces, legs)
        steps = [traces[k][3] for k in legs]
        bounds = [sum(traces[k][j] for k in group)
                  for group in (legs[:4], legs[4:]) for j in (0, 1)]
        same = same_route(steps)
        single += exact
        fewer += bounds[1] < bounds[2]
        repeated += same
        if same:
            assert seed == 20270131 and legs[0][:2] == (200, 151)
            enclosed(steps)
        if same or bounds[1] < bounds[2] or (seed == 1477 and legs[0][2] == 2787):
            print(legs, "payment bounds", bounds, "A spans", spans, "same route", same)
    result = (counts["tested"], counts["unseen"], counts["violations"],
              len(unique), single, fewer, repeated)
    print(seed, result, "distinct legs", len(traces))
    assert result == expected


def control():
    # The first seven end-to-end reports of the 200 example fit this ordered
    # endpoint model. Delay only the last display beyond P4. No relay fit assumed.
    p = [(0, 5), (4, 11), (10, 13), (7, 14)]
    q = [(1, 4), (5, 12), (13, 18), (19, 26)]
    books = (
        (p[0][0], q[0][0], p[2][0], p[1][1], q[1][1], q[2][0], p[3][1], q[3][1]),
        (p[1][0], p[0][1], q[2][1], q[3][0]),
        (q[0][1], q[1][0], p[3][0], p[2][1]),
    )
    assert all(all(x < y for x, y in zip(book, book[1:])) for book in books)
    assert all(x < y for x, y in p+q)
    assert [y-x for x, y in p] == [y-x for x, y in q[2:]+q[:2]]
    assert q[3][1] > p[3][1]


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    control()
    for seed in CASES:
        audit(seed)
