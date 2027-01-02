"""Transfer clocks to the ten new intakes and compare with the six-payment bills."""

from collections import Counter, defaultdict
from functools import cache
from gzip import decompress
from hashlib import sha256
from itertools import groupby
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
R = run_path(str(HERE / "read.py"))
T = run_path(str(HERE.parent / "tempo/read.py"))
A, Q = R["A"], R["Q"]


def trials():
    raw = decompress(A["FILE"].read_bytes())
    assert sha256(raw).hexdigest() == R["DIGEST"]
    archive = iter(json.loads(raw))
    free = Q["load"]()
    layouts = {}
    repeated = {}
    for level, scan, key, initial, marks in A["openings"]():
        if level not in layouts:
            _, readers, rings, chart, _ = Q["LAB"]["layout"](level)
            blank, _ = Q["validate_release"](
                chart, rings, "---", free[f"{level}/0"]["---"]
            )
            roles = A["roles"](readers, rings, chart)
            model = T["calibrate"](chart, readers, blank)
            layouts[level] = readers, rings, chart, roles, model
        readers, rings, chart, roles, model = layouts[level]
        books, _ = Q["validate_release"](
            chart, rings, key, free[f"{level}/{scan}"][key]
        )
        start = dict(zip(sorted(chart), initial, strict=True))
        clients = tuple(w for _, u, v in roles for w in (u, v))
        for k in (1, len(marks)):
            *info, branches = next(archive)
            assert info == [level, scan, key, k]
            prefix = R["T"]["CHECK"](chart, books, marks[k - 1][0], readers[1], k)
            opening = {w: R["at_cut"](prefix[w], start[w]) for w in clients}
            # Skip repeated graph solves only after checking the two actual scans.
            if scan:
                assert repeated.pop((level, key, k)) == (prefix, opening, branches)
                continue
            repeated[level, key, k] = prefix, opening, branches
            for funding, (history, purchase) in zip(A["FOUR"], branches, strict=True):
                assert len(history) == 20
                charged, _ = R["pay"](
                    chart,
                    clients,
                    opening,
                    [R["frame"](chart, s) for s in history[:4]],
                    purchase,
                )
                pages = prefix.copy()
                for step in history:
                    for v, h in step.items():
                        pages[int(v)] += bytes.fromhex(h)
                if not any(funding):
                    assert all(books[x].startswith(w) for x, w in pages.items())
                    control = pages
                yield level, key, k, funding, layouts[
                    level
                ], prefix, pages, control, charged
    assert next(archive, None) is None and not repeated


@cache
def journal(book):
    # Local slot, credit/debit ordinal, intake, payload. A leading issue has no wait.
    groups = []
    events = [[] for _ in range(6)]
    for incoming, chunk in groupby(book, lambda v: v % 8 >= 3):
        batch = tuple(chunk)
        slots = tuple(v % 8 for v in batch)
        assert max(slots) < 6 and len(set(slots)) == len(slots)
        if incoming:
            assert tuple(sorted(slots)) == slots
            groups.append(tuple(s - 3 for s in slots))
        for v in batch:
            events[v % 8].append((len(groups), v // 8))
    return events, groups


@cache
def common(book, free):
    # Compare complete local histories including payloads.
    def parts(word):
        return ((inc, bytes(g)) for inc, g in groupby(word, lambda x: x % 8 >= 3))

    i = last = 0
    for a, b in zip(parts(book), parts(free)):
        if a != b:
            break
        if a[0]:
            i += 1
        else:
            last = i
    return last


class Components:
    def __init__(self):
        self.parent = {}

    def root(self, x):
        p = self.parent
        while x in p:
            x = p[x]
        return x

    def join(self, a, b):
        x, y = self.root(a), self.root(b)
        if x != y:
            self.parent[y] = x


def clocks(layout, pages, control, funding, i):
    readers, _, chart, roles, model = layout
    start, passage, tie, _ = model
    funded = {b for (b, _, _), bit in zip(roles, funding, strict=True) if bit}
    ledger = {x: journal(w) for x, w in pages.items()}
    strict, upper = Components(), Components()
    graph, witness = defaultdict(list), defaultdict(list)
    routes = {}
    for x, (entries, groups) in ledger.items():
        stop = common(pages[x], control[x])
        bursts = {}
        for door, y in enumerate(chart[x][0]):
            if y not in chart:
                continue
            receipts = ledger[y][0][3 + chart[y][1].index(x)]
            for (j, v), (m, w) in zip(entries[door], receipts, strict=True):
                assert v == w and m > 0
                if j == 0:
                    continue
                a, b = (x, j), (y, m)
                witness[a].append((b, 0, 1, 1))
                witness[b].append((a, 0, 1, -1))
                if x in funded and j >= i:
                    continue
                payers = tuple(sorted(chart[x][1][p] for p in groups[j - 1]))
                # The broader test transfers calibrated handling by payer set
                # even at a sender whose earlier records have changed.
                if passage(x, payers, y):
                    graph[a].append((b, 1))
                    graph[b].append((a, -1))
                    routes[x, j, y] = m
                    if j <= stop:
                        strict.join(a, b)
                if j <= stop:
                    upper.join(a, b)
                if j in bursts:
                    z, d = bursts[j]
                    upper.join(b, d)
                    if tie(x, y, z):
                        graph[b].append((d, 0))
                        graph[d].append((b, 0))
                        strict.join(b, d)
                else:
                    bursts[j] = y, b
    assert T["Q"]["ordered"](({0: 0, 1: 1}, {}, witness, []), {}) == []
    return T["walk"](graph, start), strict, upper, routes


def check():
    count = Counter()
    strict_marks = Counter()
    invalid = Counter()
    for level, key, k, funding, layout, prefix, pages, control, paid in trials():
        readers, _, chart, roles, _ = layout
        i = 2 * k - 1
        for b, u, v in roles:
            assert len(journal(prefix[b])[1]) == len(journal(prefix[u])[1]) == i
        dates, strict, upper, routes = clocks(layout, pages, control, funding, i)
        # Before opening any clock word, the two V bills predict which
        # reader (if any) has the exclusively funded signal.
        prices = tuple(paid[v] for _, _, v in roles)
        assert prices == tuple(2 - g for g in funding)
        pick = {(1, 2): 0, (2, 1): 1}.get(prices)
        for j, (u, c, p, s) in enumerate(readers[1:]):
            _, _, v = roles[j]
            z = int(chart[u][1].index(c) in journal(prefix[u])[1][-1])
            assert (paid[u], paid[v]) == (2 - z, 2 - funding[j])
            heard = R["marks"](pages[u][len(prefix[u]) :], chart, readers[j + 1])
            assert len(heard) == 10
            tag = (
                "free"
                if sum(funding) == 0
                else "both" if sum(funding) == 2 else "own" if funding[j] else "other"
            )
            nodes = [(u, i + r) for r in range(11)]
            assert [dates[a] - dates[nodes[0]] for a in nodes] == list(range(0, 21, 2))

            def mask(comp):
                return "".join(
                    "+" if comp.root(a) == comp.root(nodes[0]) else "."
                    for a in nodes[1:]
                )

            signed, possible = mask(strict), mask(upper)
            direct = []
            for r in range(10):
                worker = (s, p)[r % 2]
                m = routes.get((u, i + r, worker))
                direct.append(routes.get((worker, m, u)) == i + r + 1)
            assert all(direct) == (j == 1 or prices[1] == 2)
            invalid[tag] += 2 * (None in heard)
            if prices[1] == 1 and j == 1:
                assert heard == [1, 0] * 5
            if prices == (1, 1) and j == 0:
                assert heard != [1, 0] * 5
            if pick == j:
                assert tag == "own" and all(direct) and heard == [1, 0] * 5
                for pos, flag in enumerate(signed, 1):
                    strict_marks[pos] += 2 * (flag == "+")
            count[tag, "tested"] += 2
            count[tag, "direct"] += 2 * all(direct)
            count[tag, "complete"] += 2 * ("." not in signed)
            count[tag, "fixed"] += 2 * signed.count("+")
            count[tag, "free"] += 2 * possible.count(".")
            if tag == "own":
                assert all(direct) and heard == [1, 0] * 5
                count[tag, "additional"] += 2 * (key[0] != "-")
                assert paid[v] == 1
    assert count["own", "additional"] == 768
    assert [strict_marks[i] for i in range(1, 11)] == [
        1024,
        1024,
        896,
        832,
        256,
        832,
        256,
        1024,
        544,
        832,
    ]
    for tag, expected in {
        "free": (1024, 1024, 10240, 0),
        "own": (1024, 256, 7520, 2016),
        "other": (512, 512, 7328, 2720),
        "both": (512, 64, 4624, 4062),
    }.items():
        assert count[tag, "tested"] == 1024
        assert (
            tuple(count[tag, m] for m in ("direct", "complete", "fixed", "free"))
            == expected
        )
        print(tag, expected, "outside the payer test", invalid[tag])
    print(
        "Priced single-arm records",
        count["own", "tested"],
        "additional",
        count["own", "additional"],
    )
    print("Dated marks with unchanged histories and ties", strict_marks)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
