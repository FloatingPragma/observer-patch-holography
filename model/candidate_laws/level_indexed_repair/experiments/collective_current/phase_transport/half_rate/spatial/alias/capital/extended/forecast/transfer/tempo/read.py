"""Transfer blank clock comparisons without timing the funded station's new issues."""

from collections import Counter, defaultdict
from functools import cache
from gzip import decompress
from itertools import combinations, groupby
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
TRIAL = run_path(str(HERE.parent / "read.py"))
CLOCK = run_path(str(HERE.parents[4] / "dates/read.py"))
A, D, Q, diff = (CLOCK[k] for k in ("A", "D", "Q", "diff"))
BOOK = TRIAL["Q"]


def calibrate(chart, readers, blank):
    """Use exactly the blank and station convention of the three-reader fit."""
    sent, got, payers, _ = A["ledger"](chart, blank, set(chart), 80)
    matches = A["matched"](sent, got)
    labels, piv, adj = D["system"](matches, payers)
    assert Q["ordered"]((labels, piv, adj, []), {}) == []
    start = readers[0][0], 1
    t = {start: {}}
    queue = [start]
    for a in queue:
        for b, f, h, sign in adj[a]:
            if b not in t:
                t[b] = diff((1, t[a]), (sign, Counter([f, h])))
                queue.append(b)
    ref = {}
    for (u, _), p in t.items():
        ref.setdefault(u, p)
    for u, *_ in readers:
        ref[u] = t[u, 1]
        assert sum(ref[u].values()) == 0
    gap = t[start[0], 2]
    assert sum(gap.values()) == 4

    def zero(row):
        return not D["reduce"](diff((4, row), (-sum(row.values()), gap)), piv)

    @cache
    def passage(x, group, y):
        terms = (("f", x, y), ("h", x, group))
        if any(k not in labels for k in terms):
            return False
        cost = Counter(labels[k] for k in terms)
        return zero(diff((1, cost), (1, ref[x]), (-1, ref[y])))

    @cache
    def same_burst(x, y, z):
        # The common handling term drops out, even at an untrained intake.
        a, b = ("f", x, y), ("f", x, z)
        if a not in labels or b not in labels:
            return False
        return zero(
            diff((1, {labels[a]: 1}), (-1, {labels[b]: 1}), (-1, ref[y]), (1, ref[z]))
        )

    print("Blank payments, variables, equations", len(matches), len(labels), len(piv))
    return start, passage, same_burst, labels


def walk(graph, start):
    dates = {start: 0}
    todo = [start]
    for a in todo:
        for b, delta in graph[a]:
            if b not in dates:
                todo.append(b)
            assert dates.setdefault(b, dates[a] + delta) == dates[a] + delta
    return dates


def unchanged(page, free):
    """Count intakes with identical journals through the following issue burst."""

    def groups(book):
        return ((inc, bytes(g)) for inc, g in groupby(book, lambda op: op >= 3))

    i = last = 0
    for a, b in zip(groups(page), groups(free)):
        if a != b:
            break
        if a[0]:
            i += 1
        else:
            last = i
    return last


def compare(model, chart, pages, free, funded, i):
    start, passage, same_burst, _ = model
    sent, got, n, _ = A["ledger"](chart, pages, set(chart))
    links = A["matched"](sent, got)
    witness, direct, strict, groups = (defaultdict(list) for _ in range(4))
    keep = {x: unchanged(pages[x], free[x]) for x in chart}
    for (x, y, _), (j, m) in links.items():
        a, b = (x, j), (y, m)
        witness[a].append((b, 0, 1, 1))
        witness[b].append((a, 0, 1, -1))
        # No timing equation at all on new issues by the grant recipient.
        if x == funded and j >= i:
            continue
        groups[a].append(b)
        if passage(x, n[a], y):
            direct[a].append((b, 1))
            direct[b].append((a, -1))
            if j <= keep[x]:
                strict[a].append((b, 1))
                strict[b].append((a, -1))
    # Equal positive handling and flight give a witness on every matched
    # link, including links deliberately withheld from the comparisons.
    assert Q["ordered"](({0: 0, 1: 1}, {}, witness, []), {}) == []
    simple = walk(direct, start)
    smaller = walk(strict, start)
    for (x, _), receipts in groups.items():
        for a, b in combinations(receipts, 2):
            if same_burst(x, a[0], b[0]):
                strict[a].append((b, 0))
                strict[b].append((a, 0))
    dates = walk(strict, start)
    return dates, simple, smaller, n, links


def check():
    TRIAL["audit"]()
    archive = iter(json.loads(decompress(TRIAL["LAB"]["FILE"].read_bytes())))
    raw = BOOK["load"]()

    @cache
    def setup(level):
        _, readers, rings, chart, _ = BOOK["LAB"]["layout"](level)
        arms = TRIAL["LAB"]["A"]["LAB"]["appointments"](readers, rings)
        blank, _ = BOOK["validate_release"](
            chart, rings, "---", raw[f"{level}/0"]["---"]
        )
        return readers, arms, rings, chart, calibrate(chart, readers, blank)

    count = Counter()
    for level, scan, key, _, marks in TRIAL["LAB"]["openings"]():
        readers, arms, rings, chart, model = setup(level)
        words, _ = BOOK["validate_release"](
            chart, rings, key, raw[f"{level}/{scan}"][key]
        )
        for k in (1, len(marks)):
            *info, copies = next(archive)
            assert info == [level, scan, key, k]
            prefix = TRIAL["CHECK"](chart, words, marks[k - 1][0], readers[1], k)
            i = 2 * k - 1
            for _, b, _ in arms:
                assert prefix[b][-1] >= 3
                assert sum(r for r, _ in groupby(prefix[b], lambda a: a >= 3)) == i
            originals = {}
            for grant, _, changes in copies:
                pages = {
                    v: prefix[v]
                    + b"".join(bytes.fromhex(step.get(str(v), "")) for step in changes)
                    for v in chart
                }
                if grant is None:
                    free = pages
                t, simple, smaller, n, links = compare(
                    model, chart, pages, free, grant, i
                )
                edges = {(x, j, y, m): r for (x, y, r), (j, m) in links.items()}
                assert len(edges) == len(links)
                for (_, b, _), (u, c, p, _) in zip(arms, readers[1:], strict=True):
                    nodes = [
                        (u, i),
                        (b, i),
                        (c, i + 1),
                        (u, i + 1),
                        (c, i + 2),
                        (u, i + 2),
                    ]
                    base = 4 * k - 4
                    assert [t[node] - base for node in nodes] == [0, 0, 1, 2, 3, 4]
                    count[level, "simple"] += all(z in simple for z in nodes)
                    count[level, "smaller"] += all(z in smaller for z in nodes)
                    early = c in n[u, i + 1]
                    assert ((b, i, c, i + 1) in edges) == early
                    assert ((c, i + 1, u, i + 1) in edges) == early
                    assert ((u, i + 1, c, i + 2) in edges) == early
                    assert ((c, i + 2, u, i + 2) in edges) != early
                    assert early or (b, i + 1, c, i + 2) in edges
                    if not early:
                        assert t[b, i + 1] == base + 2
                    j = i + int(not early)
                    pair = edges[b, j, c, j + 1], edges[c, j + 1, u, j + 1]
                    if grant is None:
                        originals[u] = pair, early
                    else:
                        previous, old = originals[u]
                        assert pair == previous and early == (old or grant == b)
                        count[level, "advanced"] += early and not old
                    if (u, i + 2) not in simple:
                        z = 64130 if level == 202 else 2020
                        assert grant == arms[1][1] and u == readers[1][0]
                        assert set(n[p, i + 2]) == {z, grant, u} and n[u, i + 2] == (p,)
                        assert (p, i + 2, u, i + 2) in edges
                        assert (p, i + 2, z, i + 2) in edges
                        assert simple[z, i + 2] == base + 4 and model[2](p, u, z)
                        assert ("h", p, n[p, i + 2]) not in model[3]
                        assert not any(v == u and j >= i + 2 for v, j, _, _ in edges)
                        count[level, "tie"] += 1
                    count[level, "all"] += 1
                    count[level, "echo"] += early
    assert next(archive, None) is None
    for level in (202, 5):
        result = {name: value for (site, name), value in count.items() if site == level}
        assert result == {
            "all": 384,
            "echo": 256,
            "advanced": 64,
            "simple": 352,
            "smaller": 264 if level == 202 else 272,
            "tie": 32,
        }
        print(level, result)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
