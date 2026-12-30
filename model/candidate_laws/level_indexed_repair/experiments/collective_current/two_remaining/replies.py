"""Reconstruct local returns from identified transfers, with the receiver withheld."""

from collections import Counter, defaultdict
import gzip
from itertools import groupby, product
import json
from pathlib import Path
from runpy import run_path


HERE = Path(__file__).resolve().parent
sample = run_path(str(HERE / "replies_run.py"))
panels = run_path(str(HERE / "mirror.py"))


def neighbours(u):
    return [2 * h + 1 - u % 2 if h % 257 != 139 else -1
            for h in panels["near"](u // 2)]


def region(u, radius):
    names = {u}
    for _ in range(radius):
        names.update({v for w in names for v in neighbours(w) if v >= 0})
    return names


class Ledger:
    """Ticket numbers start at one. Only the first three issues are immediate."""

    def __init__(self, u, word):
        sides = neighbours(u)
        incoming = sorted(v for v in sides if v >= 0)
        counts = Counter()
        self.blocks = []
        self.after = []
        self.sends = {}
        self.arrivals = {}
        for paying, block in groupby((b & 7 for b in bytes.fromhex(word)), lambda k: k < 3):
            if paying:
                for k, side in enumerate(block):
                    v = sides[side]
                    counts[u, v] += 1
                    if v < 0:
                        continue
                    key = (v, counts[u, v])
                    ix = None
                    if self.blocks and k < 3:
                        ix = len(self.blocks) - 1
                        self.after[ix].append(key)
                    self.sends[key] = ix
            else:
                tags = []
                for slot in block:
                    v = incoming[slot - 3]
                    counts[v, u] += 1
                    key = (v, counts[v, u])
                    self.arrivals[key] = len(self.blocks)
                    tags.append(key)
                assert [v for v, _ in tags] == sorted({v for v, _ in tags})
                self.blocks.append(tuple(tags))
                self.after.append([])


def longest(edges, root, size):
    """Lower bounds in a feasible difference system, with one relative origin."""
    value = {root: 0}
    active = {root}
    for _ in range(size):
        if not active:
            return value
        updated = set()
        for u in active:
            for v, delta in edges[u]:
                trial = value[u] + delta
                if v not in value or trial > value[v]:
                    value[v] = trial
                    updated.add(v)
        active = updated
    if active:
        raise ValueError("inconsistent ticket constraints")
    return value


def placement(panel, hidden):
    """Use only other readers' books, including their issues to the target."""
    assert hidden not in panel and hidden % 2 == 0
    anchors = {(v, 0) for v in neighbours(hidden) if v >= 0}
    assert anchors and all(panel[v].blocks[0].count((hidden, 1)) == 1 for v, _ in anchors)
    root = min(anchors)
    links = defaultdict(list)
    for endpoint in anchors:
        links[root].append((endpoint, 0))
        links[endpoint].append((root, 0))
    tags = {}
    for u, book in panel.items():
        for (v, n), i in book.sends.items():
            if v == hidden:
                tags[u, n] = i
            if i is not None and v in panel:
                j = panel[v].arrivals[u, n]
                links[u, i].append(((v, j), 1))
                links[v, j].append(((u, i), -1))

    # Matched tickets give equalities. Only differences between connected
    # components remain free when the local order constraints are added.
    offsets = {}
    starts = [root]
    starts.extend((u, i) for u, b in panel.items() for i in range(len(b.blocks)))
    size = 0
    for start in starts:
        if start in offsets:
            continue
        size += 1
        offsets[start] = start, 0
        stack = [start]
        while stack:
            a = stack.pop()
            for b, step in links[a]:
                relative = start, offsets[a][1] + step
                if b not in offsets:
                    offsets[b] = relative
                    stack.append(b)
                assert offsets[b] == relative
    forward, backward = defaultdict(list), defaultdict(list)
    for u, book in panel.items():
        for i in range(len(book.blocks) - 1):
            a, x = offsets[u, i]
            b, y = offsets[u, i + 1]
            if a == b:
                assert y >= x + 2
            else:
                forward[a].append((b, 2 + x - y))
                backward[b].append((a, 2 + x - y))

    lo = longest(forward, root, size)
    hi = longest(backward, root, size)
    early = {p: lo[a] + x for p, (a, x) in offsets.items() if a in lo}
    late = {p: hi[a] - x for p, (a, x) in offsets.items() if a in hi}
    if any(i is None for i in tags.values()):
        return None
    target = {key: (key[0], i) for key, i in tags.items()}
    naive = defaultdict(list)
    for ticket, ix in sorted(tags.items()):
        naive[ix].append(ticket)
    by_count = [tuple(row) for _, row in sorted(naive.items())]
    return candidates(panel, hidden, target, early, late), by_count


def candidates(panel, hidden, target, early, late):
    """Outer set of histories. Every test is necessary on the stated opening."""
    ring = neighbours(hidden)
    assert -1 not in ring
    fixed = {}
    unknown = []
    for node in target.values():
        u, i = node
        if node in early and node in late and early[node] == -late[node]:
            assert early[node] >= 0 and not early[node] % 2
            fixed[node] = early[node] // 2
        else:
            block = panel[u].blocks[i]
            if len(block) != 1 or block[0][0] != hidden:
                return None
            unknown.append(node)
    if not fixed:
        return None
    end = max(fixed.values()) + len(unknown)
    ranges = [range(early.get(node, 0) // 2, min(-late.get(node, -2 * end) // 2, end) + 1)
              for node in unknown]
    found = defaultdict(set)
    for choices in product(*ranges):
        assigned = fixed | dict(zip(unknown, choices))
        dates = defaultdict(list)
        for key in sorted(target):
            dates[assigned[target[key]]].append(key)
        rows = tuple((time, tuple(row)) for time, row in sorted(dates.items()))
        order = defaultdict(list)
        for time, row in rows:
            for v, n in row:
                order[v].append((time, n))
        if any(any(a >= b or m >= n for (a, m), (b, n) in zip(seq, seq[1:]))
               for seq in order.values()):
            continue
        for door in range(3):
            if fits(panel, hidden, ring, door, rows, assigned, early, late):
                found[rows].add(door)
    assert found
    return (len(unknown), found)


def fits(panel, hidden, ring, door, rows, assigned, early, late):
    """The first three issues used the opening. Cycle on once per later receipt."""
    paid = 0
    for time, row in rows:
        for _ in row:
            v = ring[(door + paid) % 3]
            ordinal = paid // 3 + 2
            paid += 1
            ix = panel[v].arrivals.get((hidden, ordinal))
            if ix is None:
                # The last intake can end the window before the reply.
                if time < rows[-1][0]:
                    return False
                continue
            node = v, ix
            date = 2 * (time + 1)
            if node in assigned and 2 * assigned[node] != date:
                return False
            if (node in early and early[node] > date) or (node in late and -late[node] < date):
                return False
    return True


def return_path(books, u, i, limit):
    """Use only positive immediate deliveries, stopping at the next intake."""
    active = {(u, i): [u]}
    for _ in range(limit):
        fresh = {}
        for (v, j), path in active.items():
            for w, n in books[v].after[j]:
                if w not in books:
                    continue
                k = books[w].arrivals[v, n]
                if w == u:
                    if k == i + 1:
                        return path + [w]
                else:
                    fresh.setdefault((w, k), path + [w])
        if not fresh:
            break
        active = fresh
    return None


def calibrated(books, path):
    """Are the early reciprocal tickets present on the same contacts?"""
    for u, v in zip(path, path[1:]):
        even, odd = (u, v) if u % 2 == 0 else (v, u)
        for a, i, b, j in ((odd, 0, even, 0), (odd, 1, even, 1), (even, 0, odd, 1)):
            if not any(w == b and books[b].arrivals[a, n] == j
                       for w, n in books[a].after[i]):
                return False
    return True


def ordinary(repeat=False):
    sums, examples = Counter(), {}
    field, seeds = ("EXTRA", "REPEAT") if repeat else ("FILE", "SEEDS")
    raw = json.loads(gzip.decompress(sample[field].read_bytes()))
    for seed, (number, _, pages) in zip(sample[seeds], raw, strict=True):
        assert number == seed
        ledgers = {int(u): Ledger(int(u), row) for u, row in pages.items()}
        for u in sorted(region(sample["CENTRE"], 4)):
            if u % 2:
                continue
            sums["tests"] += 1
            rest = {v: ledgers[v] for v in region(u, 5) if v != u}
            prediction = placement(rest, u)
            if prediction is None or prediction[0] is None:
                sums["incomplete"] += 1
                continue
            (undated, options), naive = prediction
            if len(options) != 1:
                sums["tie"] += 1
                continue
            (rows, doors), = options.items()
            b = ledgers[u]
            assert [row for t, row in rows] == b.blocks
            actual = [op & 7 for op in bytes.fromhex(pages[str(u)]) if op & 7 < 3]
            assert actual[0] in doors
            assert all(side == (actual[0] + i) % 3 for i, side in enumerate(actual))
            sums["hands_" + str(len(doors))] += 1
            if len(doors) == 3:
                assert all(len(block) == 3 for block in b.after[:-1])
                assert len(b.after[-1]) in (0, 3)
                sums["full_turns"] += 1
            sums["paths_only"] += int(undated == 0)
            sums["recovered"] += undated
            sums["complete"] += 1
            sums["naive_wrong"] += int(naive != b.blocks)
            sums["intakes"] += len(rows)
            sums["receipts"] += len(b.arrivals)
            opened = {**rest, u: b}
            for i, ((a, _), (z, _)) in enumerate(zip(rows, rows[1:])):
                count = z - a
                sums["intervals"] += 1
                sums["silent"] += count - 1
                if undated == 0:
                    sums["direct_silent"] += count - 1
                path = return_path(opened, u, i, 10)
                if path is None:
                    sums["untraced"] += 1
                    sums["unchecked_silent"] += count - 1
                    continue
                assert len(path) == 1 + 2 * count
                sums["return_" + str(count)] += 1
                if calibrated(opened, path):
                    sums["calibrated"] += 1
                    sums["calibrated_silent"] += count - 1
                    if count > 1:
                        credit = sum(len(row) for row in b.blocks[:i + 1])
                        examples.setdefault(count, (seed, u, credit, rows[i:i + 2], path))
    return sums, examples


def busy():
    counts = Counter()
    for level, seed, group in json.loads(gzip.decompress(panels["FILE"].read_bytes())):
        c = panels["chart"](level)
        for mode, (_, _, pair) in group.items():
            books = {c.busy(h): Ledger(c.busy(h), row)
                     for h, row in zip(c.inside, pair["high"], strict=True)}
            units = {"first": 1, "second": 1, "three": 3}.get(mode, 2)
            for h in c.inside:
                if c.distance[h] == c.end:
                    continue
                u = c.busy(h)
                b = books[u]
                for i in range(len(b.blocks) - 1):
                    replies = 0
                    for v, n in b.after[i]:
                        j = books[v].arrivals[u, n]
                        if any(w == u and b.arrivals[v, k] == i + 1
                               for w, k in books[v].after[j]):
                            replies += 1
                    assert replies >= 3 - units
                    counts[units, replies] += 1
    return counts


def sharp():
    result = []
    data = json.loads((HERE / "reply_control.json").read_text(encoding="utf-8"))
    for level, gaps, rows, _, _ in data:
        x = panels["chart"](level).home * 2 + 1
        a, b, y = neighbours(x)
        e = neighbours(y)[(neighbours(y).index(x) + 1) % 3]
        f = neighbours(e)[(neighbours(e).index(y) + 1) % 3]
        books = {u: Ledger(u, row) for u, row in zip((x, a, b, y, e, f), rows, strict=True)}
        first, second = books[x].blocks
        assert first == ((y, 1),) and books[x].after[0] == [(y, 1)]
        assert set(second) == {(a, 1), (b, 1)} | ({(y, 2)} if gaps == 2 else set())
        assert ((f, 1) in books[e].blocks[0]) == (gaps == 2)
        assert ((e, 1) in books[y].blocks[0]) == (gaps == 2)
        reply = return_path(books, x, 0, 2)
        assert reply == ([x, y, x] if gaps == 2 else None)
        result.append((level, gaps, x, y))
    return result


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled.")
    print(sharp())
    print(busy())
    print(ordinary())
    print(ordinary(True))
