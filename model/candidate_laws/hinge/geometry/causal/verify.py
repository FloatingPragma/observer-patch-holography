"""Verify the causal inequalities using integer arithmetic on paired books."""

import json
from hashlib import sha256
from collections import Counter
from math import comb

if __package__:
    from .books import extract, load, here, relation
    from .orders import realize
    from .norm import check as check_rank
else:
    from books import extract, load, here, relation
    from orders import realize
    from norm import check as check_rank


def audit_chain(case, blocks, past):
    entries, books, h = load(case)
    return audit_pages(entries, books, blocks, past), h


def audit_pages(entries, books, blocks, past):
    # Re-read the books with fresh independent per-home cursors. At any event the
    # union of the two predecessor ideals must be exactly the advertised past.
    pos = [0] * 20
    tail = [None] * 20
    ordinal = Counter()
    for k, block in enumerate(blocks):
        for r, (a, b, u) in enumerate(block):
            ordinal[a, b] += 1
            assert u == ordinal[a, b]
            i, j = books[a][pos[a]], books[b][pos[b]]
            assert i == j and sorted(entries[i][1]) == [a, b]
            ideal = 0
            pieces = {}
            for author in (a, b):
                if tail[author] is not None:
                    t, v = tail[author]
                    ideal |= past[t]
                    pieces[t] = max(pieces.get(t, 0), v)
                tail[author] = (k, r + 1)
                pos[author] += 1
            assert pieces.pop(k, 0) == r
            for t, v in pieces.items():
                if v == len(blocks[t]):
                    ideal |= 1 << t
            assert all((ideal >> t) & 1 for t in pieces)
            assert ideal == past[k]
    assert pos == list(map(len, books))
    return pos


def all_pairs(coords, past, L):
    # Block t has events with increasing time t+r/(length+1), r=1,...,length.
    # These strict tests even tolerate an error of one on either block time.
    count = sum(comb(m, 2) for m in L)
    false_edges = lost = 0
    for k, (t, *x) in enumerate(coords):
        for j, (s, *y) in enumerate(coords[:k]):
            is_past = (past[k] >> j) & 1
            d = sum((a - b) ** 2 for a, b in zip(x, y))
            if is_past:
                assert t - s > 2 and (t - s - 2) ** 2 > d, (j, k)
                count += L[j] * L[k]
            else:
                assert (abs(t - s) + 2) ** 2 < d, (j, k)
                # Controlled deletion of the final space coordinate.
                if (abs(t - s) - 2) > 0 and (abs(t - s) - 2) ** 2 > d - (
                    x[-1] - y[-1]
                ) ** 2:
                    false_edges += L[j] * L[k]
            if is_past and (t - s + 2) ** 2 <= 4 * d:
                lost += L[j] * L[k]
    return dict(
        events=sum(L),
        ordered=count,
        incomparable=comb(sum(L), 2) - count,
        deleted_axis_extra_edges_at_least=false_edges,
        double_space_lost_at_least=lost,
    )


def opening(coords, blocks, past, case="H321"):
    # Compare to an independent realizer on *every* pair, never using issue order.
    events, ranks = realize(case)
    ids = {tuple(w[:3]): i for i, w in enumerate(events)}
    n = len(ids)
    counts = []
    groups = []
    for block in blocks:
        group = [ids[e] for e in block if e in ids]
        groups.append(group)
        counts.append(len(group))
    assert sum(counts) == n == 4061
    full = (1 << n) - 1
    truth = [full] * n
    for c in range(4):
        lower = 0
        for j in sorted(range(n), key=lambda z: ranks[z][c]):
            truth[j] &= lower
            lower |= 1 << j
    masks = [sum(1 << i for i in g) for g in groups]
    for k, group in enumerate(groups):
        if group:
            low = 0
            for j in range(k):
                if (past[k] >> j) & 1:
                    low |= masks[j]
            for i in group:
                assert truth[i] == low
                low |= 1 << i
    return all_pairs(coords, past, counts)


def verify(case):
    p, L, h, blocks = extract(case)
    past, cover, critical = relation(p)
    pos, again = audit_chain(case, blocks, past)
    assert h == again
    file = here / "H321_3.txt"
    coords = [tuple(map(int, line.split())) for line in file.read_text().splitlines()]
    assert len(p) == len(coords) and all(len(x) == 4 for x in coords)
    record = dict(
        source=h,
        coordinates=sha256(file.read_bytes()).hexdigest(),
        books=pos,
        blocks=len(p),
        covers=len(cover),
        criticalPairs=len(critical),
        timeShift=max(x[0] for x in coords) + 2,
        full=all_pairs(coords, past, L),
    )
    assert (
        record["full"]["deleted_axis_extra_edges_at_least"]
        and record["full"]["double_space_lost_at_least"]
    )
    record["opening"] = opening(coords, blocks, past, case)
    check_rank(blocks, coords, case)
    assert record == json.loads((here / f"{case}_checked.json").read_bytes())
    return record


if __name__ == "__main__":
    assert __debug__
    for key in ("H321", "H881"):
        print(key, verify(key), flush=True)
