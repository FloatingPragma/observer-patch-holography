"""Identify service comparisons from unsegmented ordinary local books."""

from collections import Counter, defaultdict
from itertools import groupby
import gzip
import json
from pathlib import Path
from runpy import run_path


HERE = Path(__file__).resolve().parent
meter = run_path(str(HERE / "moments.py"))
lab = run_path(str(HERE / "align_run.py"))
longest = run_path(str(HERE / "replies.py"))["longest"]


def align(near, words):
    """Match directed tickets and immediate payments. No cuts or dates supplied."""
    edges = [[]]
    incoming = defaultdict(list)
    outgoing = defaultdict(list)
    reports = {}
    groups = {}
    for u, word in words.items():
        order = sorted(v for v in near[u] if v >= 0)
        rows = []
        groups[u] = []
        node = 0
        for issue, block in groupby(word, lambda k: (k & 7) < 3):
            if issue:
                for i, ticket in enumerate(block):
                    # An uninterrupted run has full triples before its last group.
                    offset = (1 if node else 1 + u % 2) + 2 * (i // 3)
                    v = near[u][ticket & 7]
                    if v in words:
                        outgoing[u, v].append((node, offset, ticket >> 3))
                    rows.append((node, offset))
            else:
                node = len(edges)
                edges.append([])
                if not groups[u]:
                    edges[0].append((node, 2 - u % 2))
                start = len(rows)
                for ticket in block:
                    v = order[(ticket & 7) - 3]
                    if v in words:
                        incoming[v, u].append((node, ticket >> 3))
                    rows.append((node, 0))
                assert 1 <= len(rows) - start <= 3
                groups[u].append((node, start, len(rows)))
        reports[u] = rows

    assert outgoing.keys() == incoming.keys()
    for key, paid in outgoing.items():
        for (i, offset, a), (j, b) in zip(paid, incoming[key], strict=True):
            assert a == b
            edges[i].append((j, offset))
            edges[j].append((i, -offset))

    ranks = [None] * len(edges)
    ranks[0] = 0
    queue = [0]
    for i in queue:
        for j, offset in edges[i]:
            rank = ranks[i] + offset
            if ranks[j] is None:
                ranks[j] = rank
                queue.append(j)
            assert ranks[j] == rank
    # Keep only unanchored blocks in the remaining difference system.
    # No end-of-file position is treated as a clock mark.
    direct = len(queue) - 1
    if len(queue) != len(edges):
        forward, backward = defaultdict(list), defaultdict(list)

        def bound(a, b, step):
            if ranks[a] is not None:
                step += ranks[a]
                a = 0
            if ranks[b] is not None:
                step -= ranks[b]
                b = 0
            if a == b:
                assert step <= 0
            else:
                forward[a].append((b, step))
                backward[b].append((a, step))

        for a, links in enumerate(edges):
            if ranks[a] is None:
                for b, step in links:
                    bound(a, b, step)
        for blocks in groups.values():
            for (a, _, stop), (b, start, _) in zip(blocks, blocks[1:]):
                assert start > stop
                bound(a, b, 2 * ((start - stop + 2) // 3))
        size = len(edges) - direct
        lower = longest(forward, 0, size)
        negative = longest(backward, 0, size)
        for i in lower.keys() & negative.keys():
            assert lower[i] <= -negative[i]
            if lower[i] == -negative[i]:
                ranks[i] = lower[i]
    dates = {u: [None if ranks[i] is None else ranks[i] + delta for i, delta in rows]
             for u, rows in reports.items()}
    return dates, groups, direct


def measurements(level, pages, panel=None):
    words = {int(u): bytes.fromhex(row) for u, (row, _) in pages.items()
             if panel is None or int(u) in panel}
    near = {u: meter["neighbours"](level, u) for u in words}
    times, groups, direct = align(near, words)
    return words, near, times, groups, direct


def outer(pages, supplement):
    """Use a small company of neighbours only at the six peripheral readers."""
    region = lab["region"]["region"]
    inside = {h for u in lab["EDGE"] for h in region(u // 2, 5)}
    local = {u: row for u, row in pages.items() if int(u) // 2 in inside}
    rings = lab["rings"]()
    assert set(supplement) == {str(u) for ring in rings for u in ring}
    for i, ring in enumerate(rings[:2], 1):
        local.update({str(u): (supplement[str(u)], "") for u in ring})
        _, _, times, _, _ = measurements(202, local)
        yield i, {u: times[u] for u in lab["EDGE"]}


def encounter(pages):
    """Recover the two routes and compare three returns with no service cuts."""
    x, y, z, b = 123598, 123597, 129330, 123608
    path = (x, 123595, y, 123610, 123593, 123615, b)
    words, near, times, _, _ = measurements(202, pages, path)
    assert all(max(word) <= 5 for word in words.values())
    rank = [t for v, t in zip(words[x], times[x]) if v >= 3][94]
    assert rank is not None
    local = {}
    for u in path:
        # Use only the seven books. A final untimed block can be ignored
        # only if its predecessor already lies beyond the comparison.
        first_missing = times[u].index(None) if None in times[u] else len(times[u])
        assert times[u][first_missing - 1] > rank + 6
        local[u] = list(zip(words[u], times[u]))[:first_missing]

    def read_at(u, t):
        k = [v & 7 for v, when in local[u] if when == t]
        if u % 2 == t % 2:
            assert all(v >= 3 for v in k)
            return [sorted(near[u])[v - 3] for v in k]
        assert all(v < 3 for v in k)
        return [near[u][v] for v in k]

    # All sites in these paths have three working contacts.
    assert all(-1 not in near[u] for u in path)
    assert read_at(x, rank) == [y]
    active = {x: 2}
    history = []
    for t in range(rank + 1, rank + 6):
        missed = defaultdict(set)
        for u, count in active.items():
            previous = [v for v, when in local[u] if when < t and v < 3][-1]
            absent = {near[u][(previous - i) % 3] for i in range(count)}
            assert set(near[u]) - set(read_at(u, t)) == absent
            for v in absent:
                missed[v].add(u)
        for v, payers in missed.items():
            end_credit = sum(k >= 3 and when <= t for k, when in local[v])
            assert end_credit == {
                1: {123595: 90, y: 110}, 2: {123610: 107, x: 97},
                3: {123615: 115, 123593: 86}, 4: {b: 118, x: 99}, 5: {y: 114},
            }[t - rank][v]
            balance = sum(1 if k < 3 else -1 for k, when in local[v] if when < t)
            assert balance == 3 and set(near[v]) - set(read_at(v, t)) == payers
        history.append(sorted((u, v) for v, senders in missed.items() for u in senders))
        active = {v: len(senders) for v, senders in missed.items()}
    assert active == {y: 2} and read_at(y, rank + 5) == [z]
    assert read_at(y, rank + 6) == [x]

    # Compare Y and its three neighbours. Each Y to Z to Y return is
    # immediate at both ends. B also returns the first two payments.
    words, near, times, groups, _ = measurements(202, pages, (x, y, b, z))
    assert all(None not in row for row in times.values())

    def ticket(u, v, t):
        k = near[u].index(v)
        received = sorted(near[v]).index(u) + 3
        issues = [r for op, r in zip(words[u], times[u]) if op == k]
        receipts = [r for op, r in zip(words[v], times[v]) if op == received]
        assert issues == receipts
        return issues.index(t) + 1

    credits = []
    for t in range(rank - 1, rank + 6, 2):
        credits.append(sum(k >= 3 and when <= t for k, when in zip(words[y], times[y])))
        if t < rank + 5:
            turn = (t - rank + 1) // 2
            assert ticket(y, z, t + 1) == 37 + turn
            assert ticket(z, y, t + 2) == 38 + turn
            if turn < 2:
                assert ticket(y, b, t + 1) == 37 + turn
                assert ticket(b, y, t + 2) == 39 + turn
    return rank, history, credits


def totals(level, pages, supplement=None):
    words, near, times, groups, direct = measurements(level, pages)
    tally = Counter(direct=direct)
    tally["original"] = sum(row.count(None) for row in times.values())
    tally["unplaced"] = sum(times[u][start] is None
                            for u, blocks in groups.items() for _, start, _ in blocks)
    if supplement is not None:
        for i, ranks in outer(pages, supplement):
            for u, row in ranks.items():
                assert len(row) == len(times[u])
                for j, t in enumerate(row):
                    before = times[u][j]
                    if t is not None and before is None:
                        tally["extra_" + str(i)] += 1
                        if i == 2:
                            times[u][j] = t
                    elif t is not None:
                        assert t == before
    for u, ranks in times.items():
        tally["books"] += 1
        tally["known"] += int(None not in ranks)
        for i, (_, start, end) in enumerate(groups[u]):
            rank = ranks[start]
            tally["intakes"] += 1
            if rank is not None:
                tally["identified"] += 1
                tally["wrong"] += int(rank != 2 - u % 2 + 2 * i)
        # Now reveal the supplied checks.
        changes = list(map(int, pages[str(u)][1]))
        start = len(words[u]) - sum(changes)
        assert all(t is None or 0 < t <= 56 for t in ranks[:start])
        for t, n in enumerate(changes, 57):
            tally["events"] += n
            for found in ranks[start:start + n]:
                assert found is None or t == found
                tally["matched"] += int(found is not None)
            start += n
    return tally


def report():
    raw = json.loads(gzip.decompress(meter["sample"]["FILE"].read_bytes()))
    counts = {2: Counter(), 202: Counter()}
    expanded = {s: rows for s, _, _, rows in json.loads(gzip.decompress(lab["FILE"].read_bytes()))}
    for level, seed, _, pages in raw:
        added = expanded[seed] if level == 202 else None
        counts[level].update(totals(level, pages, added))
        if (level, seed) == (202, 86103):
            observation = encounter(pages)
    return counts, observation


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled.")
    print(report())
