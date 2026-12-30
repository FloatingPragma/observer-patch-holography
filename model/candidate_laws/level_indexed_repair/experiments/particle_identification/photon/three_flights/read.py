"""Check bilateral science and reference tickets, clock order, coincidences and feedback."""

from collections import Counter, defaultdict
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
d = run_path(str(HERE / "design.py"))
peers = d["peers"]
S, C = d["source"], d["catch"]
GATES = (2004, 2007, 1988, 1825)
SIDES = (2027, 2000, 1827, 1830)
LONG, SCIENCE, SHORT = 167, 417, 1601
FRESH = {16: "0405020300", 18: "0504020300", 22: "0503040200", 24: "0503020400"}


def decode(pages, reverse):
    logs = {}
    paid = Counter()
    heard = Counter()
    for label, word in pages.items():
        u = int(label)
        doors = peers(u)
        order = sorted(
            (v for v in doors if not d["opt"]["GRID"]["drains"](202, v)),
            reverse=reverse,
        )
        book = []
        for w in bytes.fromhex(word):
            if w < 3:
                v = doors[w]
                paid[u, v] += 1
                book.append(("out", v))
            else:
                v = order[w - 3]
                heard[v, u] += 1
                book.append(("in", v))
        logs[u] = book
    assert paid == heard
    return logs


def check_flights(logs, paths, blocked):
    assert logs[S] == [("out", path[1]) for path in paths]
    assert len({u for path in paths for u in set(path[1:-1])}) == sum(
        len(set(path[1:-1])) for path in paths
    )
    for j, path in enumerate(paths):
        if blocked and j == 2:
            path = path[:4]
            assert logs[path[-1]] == [("in", path[-2])]
        expected = defaultdict(list)
        for u, v in zip(path, path[1:]):
            expected[u].append(("out", v))
            expected[v].append(("in", u))
        for u in set(path[1:-1]):
            assert logs[u][: len(expected[u])] == expected[u], (
                u,
                path,
                logs[u],
                expected[u],
            )
    if blocked:
        assert logs[SHORT][:2] == [("in", C), ("out", C)]
    arrivals = [v for how, v in logs[C] if how == "in"]
    assert Counter(arrivals) == Counter((SHORT, SCIENCE, LONG))
    return arrivals


def outcomes(name, guard=True):
    window = name != "books"
    guide = name == "guide"
    raw = d["opt"]["load"](HERE / (("guard-" if guard else "") + name + ".json.gz"))
    if guard:
        references, short = d["guarded"](window)
        rails = {len(v) - 1: v for v in references}
    elif window:
        rail, short = d["window_rails"]()
        rails = {22: rail}
    else:
        rail, short = d["rails"]()
        avoid = set(short) | {u for path in d["flights"].values() for u in path}
        longer = d["lengthen"](rail, avoid)
        rails = {len(v) - 1: v for v in (rail, longer, d["lengthen"](longer, avoid))}
    assert len(raw) == 4 * len(rails) * 4
    catch = {}
    for (sector, turn), original in d["flights"].items():
        gates = dict(zip(GATES, SIDES, strict=True))
        flight = d["flights"][2, 1] if guide else original
        if guide:
            n = (len(original) - len(flight)) // 2
            detours = set(GATES[:n])
            expanded = []
            for u in flight:
                expanded.append(u)
                if u in detours:
                    expanded.extend((gates[u], u))
            flight = expanded
        hops = len(flight) - 1
        assert len(original) - 1 == hops
        for length, rail in rails.items():
            for blocked in (False, True):
                for reverse in (False, True):
                    k = f"{sector}/{turn}/{length}/{int(blocked)}/{int(reverse)}"
                    pages = raw[k]
                    assert pages[str(S)] == "020001"
                    logs = decode(pages, reverse)
                    assert logs.get(1603, []) in ([], [("in", 1606)])
                    got = check_flights(logs, (rail, flight, short), blocked)
                    if not blocked:
                        counts = {SCIENCE: hops, SHORT: len(short) - 1, LONG: length}
                        expected = sorted(
                            counts, key=lambda u: (counts[u], -u if reverse else u)
                        )
                        assert got == expected
                        # The catcher starts vacant. Only its second receipt
                        # can fund the first issue, with both words on its clock.
                        science_index = logs[C].index(("in", SCIENCE))
                        marker_index = logs[C].index(("in", LONG))
                        if hops == length:
                            assert abs(science_index - marker_index) == 1
                        if length == 26:
                            assert got == [SHORT, SCIENCE, LONG]
                        if window and not reverse:
                            assert pages[str(C)] == FRESH[hops]
                    else:
                        assert got[-1] == SHORT
                        assert logs[C].index(("out", SHORT)) < logs[C].index(
                            ("in", SHORT)
                        )
                    catch[k] = pages[str(C)]
    return catch


def pilot():
    books = d["opt"]["load"](HERE / "books.json.gz")
    window = d["opt"]["load"](HERE / "window.json.gz")
    guide = d["opt"]["load"](HERE / "guide.json.gz")
    assert len(books) == 48 and len(window) == len(guide) == 16
    for case in (books, window, guide):
        for key, pages in case.items():
            logs = decode(pages, key.endswith("/1"))
            assert logs[S] == [("out", 1947), ("out", 2035), ("out", 1943)]
            assert sum(direction == "in" for direction, _ in logs[C]) == 3
    a = decode(books["2/1/22/0/0"], False)[1603]
    b = decode(books["2/1/22/0/1"], True)[1603]
    assert a[:2] == [("in", 1606), ("in", 1624)] and b[:2] == a[:2][::-1]
    assert a[2:] == b[2:] == [("out", 164), ("out", 1624)]
    assert {k: v[str(C)] for k, v in guide.items()} == {
        k: v[str(C)] for k, v in window.items()
    }


def main():
    pilot()
    sweep = outcomes("books")
    fixed = outcomes("window")
    controls = outcomes("guide")
    for sector, turn, expected in ((2, 1, [1, 1]), (4, 1, [2, 1])):
        for reverse in (False, True):
            order = sorted(peers(C), reverse=reverse)
            elapsed = []
            for length in (22, 26):
                raw = sweep[f"{sector}/{turn}/{length}/0/{int(reverse)}"]
                arrivals = [order[k - 3] for k in bytes.fromhex(raw) if k >= 3]
                elapsed.append(arrivals.index(SCIENCE) - arrivals.index(SHORT))
            assert elapsed == expected
    assert fixed == controls
    assert len({v for k, v in sweep.items() if k.endswith("/26/0/0")}) == 1
    assert len({v for k, v in fixed.items() if k.endswith("/0/0")}) == 4
    assert len({v for k, v in fixed.items() if k.endswith("/0/1")}) == 3
    print(
        "80 pilot books and 64 guarded trials verified. The fixed catcher resolves four original openings in one exposure. The same source with passive guide detours reproduces all sixteen endpoint books."
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
