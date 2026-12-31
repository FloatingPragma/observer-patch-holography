"""Cross-check the three-listener clock against a separate set of timing circuits."""

from collections import Counter, defaultdict
from copy import copy
from functools import lru_cache
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
P = run_path(str(HERE / "peer_response.py"))
S, A, C, K = (P[k] for k in ("S", "A", "C", "K"))
L = run_path(str(HERE / "peer_listen.py"))
PINS = {
    "dial": "238e0b47bd074fc7fe40502f14696d8dc5c9102d8588134165b9e632a9e26987",
    "transfer": "b10e15d63a0d5e02666f403fb6b22528017da252e981a8ff8363e633af0ae584",
    "warm": "b8196730308687fb88e7c66d5d7d7cf54bb59621015bd3fb153bd6f61b38bac4",
    "reserve": "5d9a1019d2c4c2b7f4a5d120df34619fc1af3ff7d516d2d7c05fc64817ed022d",
    "route": "d15c7470839bd7fe3d537748f9b673a17a177a7af2cafc0fcafdab751c1d188e",
    "source": "eb385435ad03c391c21dfaccadb179a328f96f90d8a498cbe407feaacec283c2",
    "listen": "8d2d20d8bf1fda7f4f20876220af8619b3af504809551c1468d20d0e04990096",
    "gate": "dafcddb0db932f2eddf6f252ba992e1213fa6513c073bbab7c9bd4f3b50e44a8",
}
WHEN = ("early", "late")
GRID = {f"{i}/{j}/{w}" for i in range(5, 11) for j in range(5, 10) for w in WHEN}
CUT = {"9/9/late", "10/9/late"}


def inputs():
    chart, homes, pulses, data, _ = S["inputs"]()
    controls = P["calibration_books"](chart, pulses)
    reserve = S["load"]("peer_reserve.json.gz", PINS["reserve"])
    A["extend"](chart, reserve)
    assert set(reserve["records"]) == {"48", "79", "110", "83"}
    for home, row in reserve["records"].items():
        assert row["grant"][::2] == [int(home), 97]
        pulses.append(row["books"])
    archives = {k: P["new_cases"](chart, k, pin)
                for k, pin in (P["SPLITS"] | PINS).items() if k != "reserve"}
    controls.extend(archives["seven"][k]["books"] for k in ("direct", "later"))
    calibrators = [archives["transfer"].pop("calibration")]
    for name in ("match", "route", "warm"):
        calibrators.extend(archives[name].values())
    for row in calibrators:
        assert C["entries"](chart, row["books"], 33)[:7] == [16, 54, -52, -16, 16, 52, -54]
        controls.append(row["books"])
    assert len(pulses) == 29 and len(controls) == 19
    area = homes | {94, 96, 98, 100, 79, 48, 73, 102, 75, 77, 50, 54, 137, 110, 104, 83, 139, 147}
    assert len(area) == 42
    for name, row in data["race"]["cases"].items():
        n, when = name.split("/")
        assert row == archives["dial"][f"{n}/7/{when}"]
    first = archives["dial"] | archives["transfer"]
    second = archives["source"]
    assert len(first) == 48 and len(second) == 54 and first.keys() <= second.keys()
    collections = {"67": first.copy(), "69": second.copy(), "27": {}, "gate": archives["gate"]}
    for name, row in archives["listen"].items():
        arm, key = name.split("/", 1)
        assert key not in collections[arm]
        collections[arm][key] = row
    assert all(set(rows) == GRID for rows in collections.values())
    return chart, area, pulses, controls, collections, set(first)


def registration(chart, books, labels, edges, offsets):
    """Two strict datings. Shift a receipt at 7 only after hearing 0.

    For a receipt in slot s at rank k use 16k + 2(s+1), optionally plus
    the bit. Issues at k fit in (16k-4, 16k-3) in their local order.
    ranks() checks the window separations and all unit advances.
    """
    dates, last = {}, {}
    for h, raw in books.items():
        u = int(h)
        count = Counter()
        previous = -1
        for op in bytes.fromhex(raw):
            if op < 3:
                continue
            p = chart[u][1][op-3]
            count[p] += 1
            event = p, u, count[p]
            date = 16*labels[event] + 2*(op-2)
            dates[event] = date, date + int((u, p, previous) == (7, 16, 0))
            last[event] = previous
            previous = p
    for a, b, term, _ in edges:
        key = term, last[a], last[b]
        pair = tuple(y-x for x, y in zip(dates[a], dates[b], strict=True))
        assert min(pair) > 0 and offsets.setdefault(key, pair) == pair
    return dates


def change(dates, first, second):
    return tuple(y-x for x, y in zip(dates[first], dates[second], strict=True))


def panel(chart, books, area, launch=True, offsets=None, *, when=None, after=()):
    """Previous local issues on both sides. A separate value before any issue."""
    visible = {h: raw for h, raw in books.items() if int(h) in area}
    previous = {}
    for h, raw in visible.items():
        u = int(h)
        count = Counter()
        door = -1
        for op in bytes.fromhex(raw):
            if op < 3:
                door = op
            else:
                p = chart[u][1][op-3]
                count[p] += 1
                previous[p, u, count[p]] = door
    edges = []
    for a, b, term, payers in P["evidence"](chart, visible, area, launch):
        assert term[-1] == (previous[a] == -1)
        edges.append((a, b, (*term[:-1], previous[a], previous[b]), payers))
    trigger = {"early": (0, 7, 1), "late": (5, 12, 1)}.get(when)
    if trigger is not None:
        after = [(trigger, (16, h, 1)) for h in chart[16][0]]
    labels = P["ranks"](chart, books, edges, after=after)
    if offsets is not None:
        dates = registration(chart, books, labels, edges, offsets)
        if trigger is not None:
            a, b = change(dates, (16, 7, 2), (16, 7, 3))
            assert b == a+1
    return edges


def extend(base, releases):
    """Reuse the pulse elimination without sharing flight equations between folds."""
    cal = copy(base)
    cal.keys = base.keys.copy()
    cal.basis = base.basis.copy()
    for edges in releases:
        for loop in A["T"]["circuits"](edges):
            for term in loop:
                cal.keys.setdefault(term, len(cal.keys))
            row = A["reduce_row"](cal.encode(loop), cal.basis)
            if row:
                cal.basis[max(row)] = row
    return cal


def elapsed(edges):
    return S["span"](P["graph"](edges), (16, 7, 2), (16, 7, 3))


def timer(cal, unit):
    @lru_cache(None)
    def certified(items):
        # If all delays have weight one, any multiple must be this one.
        # Only the exact row implication certifies it for the other datings.
        row = dict(items)
        n, rem = divmod(sum(row.values()), 2)
        assert not rem and n > 0
        assert cal.implies(P["add"](row, unit, -n)), n
        return n

    def read(edges):
        path = elapsed(edges)
        return None if path is None else certified(tuple(sorted(path.items())))
    return read


def two_queries_fail(rows, answers):
    """For every first choice, some indistinguishable group defeats every second."""
    homes = {h for row in rows.values() for h in row["books"]}

    def split(keys, h):
        groups = defaultdict(list)
        for k in keys:
            groups[rows[k]["books"].get(h, "")].append(k)
        return groups.values()

    @lru_cache(None)
    def enough(block):
        return any(all(len({answers[k] for k in group}) == 1 for group in split(block, h))
                   for h in homes)

    return all(any(not enough(tuple(group)) for group in split(rows, h)) for h in homes)


def additive(row):
    """Previous door affects the receiver as a separate additive delay."""
    out = {}
    for term, n in row.items():
        P["add"](out, {(0, *term[:7], term[7] == -1): n})
        P["add"](out, {(1, term[1], term[3], *term[6], term[8]): n})
    return out


def additive_dial(panels, unit, flights):
    def select(rows):
        return K["W"]["thin"]([eq for row in rows if (eq := additive(row))])

    cal = A["Calibration"](*panels, select=select)
    joint = []
    waiting = []
    for key, edges in flights.items():
        i, j, _ = key.split("/")
        i, j = int(i), int(j)
        row = additive(P["add"](elapsed(edges), unit, -min(i, j)))
        resolved = cal.implies(row)
        assert resolved == (i <= j or (i, j) == (10, 9)), key
        if i == j:
            joint.append(edges)
        if not resolved:
            waiting.append(row)
    assert len(joint) == 10 and len(waiting) == 22
    # The ten joint flights can now calibrate the other flights.
    extra = A["Calibration"](*panels, *joint, select=select)
    assert all(extra.implies(row) for row in waiting)


class Listeners:
    """Pass only queried books to a reader and enforce the three-site budget."""

    def __init__(self, books):
        self.books = books
        self.sites = set()

    def __getitem__(self, name):
        self.sites.add(name)
        assert len(self.sites) <= 3
        return self.books[name]


def check_records(chart, area, arm, rows, read, earlier, offsets):
    route = json.loads((S["PEER"].parent / "forecast.json").read_text())["source"]
    answers, original = {}, Counter()
    for key, row in rows.items():
        i, j, when = key.split("/")
        i, j = int(i), int(j)
        short = arm in ("27", "gate")
        projected = (13 if i >= 8 else 21) if short else 32 if arm == "69" else 23
        books = S["check_launch"](chart, row, when, not short and when == "early", projected, route)
        word = C["entries"](chart, books, 16)
        assert word[:11] == [-33, -7, -29] + S["TURN"] + [7, -33]
        # The second source can bring the 29 reply forward by one return.
        changed = arm == "27" and when == "late" and j == 9 and i >= 8
        threshold = 8 if changed else j
        expected = [33, -7, 29] if i < threshold else [29, 33, -7] if i == threshold else [29, -7, 33]
        assert word[11:14] == expected
        if short and when == "late" and j == 9 and i >= 8:
            third = 46 if changed else 50
            assert L["hear"](chart, books, 31, 3) == (46, 14, third)
            if arm == "gate":
                for h, prefix in ((96, [71, -131, 131, -71]), (131, [96, -170, 170, -96]),
                                  (170, [131, -131])):
                    assert C["entries"](chart, books, h)[:len(prefix)] == prefix
        try:
            proposal = L["reading"](chart, Listeners(books))
        except KeyError:
            proposal = None
        original[proposal is None, proposal == min(i, j)] += 1
        assert L["hear"](chart, books, 7, 6) == (0, 16, 16, 18, 0, 16)
        measured = read(panel(chart, books, area, offsets=offsets, when=when))
        if arm == "27" and key in CUT:
            assert measured is None
            # Even every book together leaves the two endpoints disconnected.
            all_edges = panel(chart, books, set(map(int, books)), when=when)
            assert elapsed(all_edges) is None
        else:
            assert measured == min(i, j), (arm, key, measured)
        assert L["revised"](chart, Listeners(books)) == measured, (arm, key)
        answers[key] = measured
    if arm == "27":
        assert original == {(False, True): 43, (False, False): 11, (True, False): 6}
    if arm in ("67", "69"):
        assert original == {(False, True): 60}
    if arm == "67":
        assert two_queries_fail({k: rows[k] for k in earlier}, answers)
    return answers


def check():
    chart, area, pulses, controls, collections, earlier = inputs()
    assert len({r["books"]["7"] for rows in collections.values() for r in rows.values()}) == 1
    offsets = {}
    panels = [panel(chart, b, area, False, offsets) for b in pulses]
    panels.extend(panel(chart, b, area, offsets=offsets) for b in controls)
    labels = P["ranks"](chart, pulses[0], panels[0])
    dates = registration(chart, pulses[0], labels, panels[0], offsets)
    assert change(dates, (0, 5, 34), (0, 5, 35)) == (32, 32)
    unit = P["gap"](P["graph"](panels[0]), 0, 5, 34)
    assert sum(unit.values()) == 2
    base = A["Calibration"](*panels, select=K["W"]["thin"])
    counts = Counter()
    for source, targets in (("67", ("69", "27", "gate")), ("69", ("67",))):
        training = [collections[source][k]["books"] for k in sorted(earlier)]
        flights = {k: panel(chart, collections[source][k]["books"], area) for k in sorted(earlier)}
        if source == "67":
            additive_dial(panels, unit, flights)
        cal = extend(base, flights.values())
        read = timer(cal, unit)
        for arm in targets:
            rows = collections[arm]
            assert all(row["books"] not in training for row in rows.values())
            answers = check_records(chart, area, arm, rows, read, earlier, offsets)
            counts.update(answers.values())
            print(arm, Counter(answers.values()), flush=True)
    assert counts == {5: 80, 6: 64, 7: 48, 8: 32, 9: 14, None: 2}


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:]:
        raise SystemExit("Enable assertions. No arguments needed.")
    check()
