"""Compare work and return times on a single purchase, including a blind route control."""

from collections import defaultdict
from pathlib import Path
from runpy import run_path
import json
import sys

M = run_path(str(Path(__file__).with_name("peer_separate.py")))
B, Z, P, A, S, diff = (M[k] for k in ("B", "Z", "P", "A", "S", "diff"))
C = B["C"]
WEIGHT = "50a7c3fb142d1a72c44e64b73716eea108ae81e70522146db73a37001c960869"
BRIDGE = "9a9d9bca3185bbfdfc91edab1d796411bfdaf8dc75bc718d2d276b7d51fd175c"
ORIGINAL = "1b866acd06789f07675babac1b8bc92810d663d87589d4cbf7885a428c80637e"
LOOPS = {"7": [], "8": [110, 79], "9": [110, 83, 110, 79],
         "10": [110, 147, 110, 83, 110, 79], "control": [108, 79, 110, 79]}


def join(first, second):
    return {k: first.get(k, "") + second.get(k, "") for k in first.keys() | second.keys()}


def preparation(chart, row):
    pages = defaultdict(bytearray)
    versions = {}
    for (u, index, amount), v in row["actions"]:
        assert amount == 1
        assert versions.setdefault(u, index-len(pages[u])) + len(pages[u]) == index
        pages[u].append(chart[u][0].index(v))
        pages[v].append(3 + chart[v][1].index(u))
    assert {str(u): w.hex() for u, w in pages.items()} == row["paid"]
    roster = {u: ([-1 if v == 6452 else v for v in dest], slots)
              for u, (dest, slots) in chart.items()}
    C["R"]["local_clocks"](roster, join(row["paid"], row["books"]))
    return versions


def mount(chart, row):
    preparation(chart, row)
    assert row["purchase"] == [27, 220, 1] and "27" not in row["paid"]


def prices(chart, row, route):
    stops = {"rest": len(route)-1}
    for h in (12, 52):
        for j, index in enumerate([i for i, u in enumerate(route) if u == h][:2], 1):
            stops[f"{h}/{j}"] = index
    assert row["cuts"].keys() == stops.keys()
    for label, index in stops.items():
        cut = row["cuts"][label]
        u = route[index]
        assert cut["home"] == u
        pre, arms = cut["prefix"], cut["arms"]
        assert C["R"]["follow"](chart, pre, 27) == route[:index+1]
        version = {12: 326, 52: 76, 207: 0}[u] + len(bytes.fromhex(
            row["paid"].get(str(u), "") + pre[str(u)]))
        assert version == cut["version"]
        assert arms.keys() == {"original", "parked", "replaced"}
        original = arms["original"]
        assert join(pre, original["suffix"]) == row["books"]
        assert arms["parked"]["suffix"] == {}
        assert arms["replaced"]["suffix"] == original["suffix"]
        assert arms["replaced"]["price"] == original["price"]
        for mode, arm in arms.items():
            ticket = [u, version, 1]
            assert arm["parked"] == (None if mode == "original" else ticket)
            assert arm["replacement"] == (ticket if mode == "replaced" else None)
            bill = arm["price"]
            first = int(label == "rest") + int(mode == "parked")
            assert bill["bids"] == [[ticket]*first, [[u, version+1, 1]], [[u, version+2, 1]]]
            # Three actual issues, one signed receipt at each neighbour.
            issued, _, _ = C["R"]["local_clocks"](chart, bill["books"])
            assert set(issued) == {(u, v) for v in chart[u][0]}
            assert len(bytes.fromhex(bill["books"][str(u)])) == 3
            assert bill["books"] == original["price"]["books"]
            C["R"]["local_clocks"](chart, join(join(row["paid"], pre), bill["books"]))


def read(chart, books):
    """Use only the delivered words. No mount, setting, price or purchase index."""
    route = C["R"]["follow"](chart, books, 27)
    assert C["entries"](chart, books, 12) == [27, -5, 5, -25]
    edges = B["histories"](chart, books, set(map(int, books)))
    graph = P["graph"](edges)
    full = S["span"](graph, (27, 12, 1), (5, 12, 1))
    assert full and all(n == 1 for n in full.values())
    if "52" not in books:
        return "plain", route, full, None
    local = {h: books[h] for h in ("79", "110") if h in books}
    payers = M["before"](chart, local, 79, 52)
    name = "control" if payers == (52, 108, 110) else str(M["left"](chart, local))
    inner = S["span"](graph, *M["X"])
    assert inner and inner.items() <= full.items()
    return name, route, full, inner


def boundary(path):
    """Response of a signed span to a shift of any one receipt description."""
    change = defaultdict(int)
    for k, n in path.items():
        change[k[1], k[3], k[-1]] += n
        change[k[0], k[1], k[-2]] -= n
    return {k: v for k, v in change.items() if v}


def branch(edges, destinations):
    event = (7, 16, 1)
    terms = defaultdict(int)
    for v in destinations:
        [(event, key)] = [(b, k) for a, b, k, _ in edges if a == event and b[1] == v]
        terms[key] += 1
    assert event == (16, 7, 3)
    return dict(terms)


def bridge(chart, area, records, route, gap):
    """Compare two paths from the same first receipt to the same final receipt."""
    extra = P["new_cases"](chart, "bridge", BRIDGE)
    assert set(extra) == {"108/early", "108/late"}
    right = [33, 54, 75, 48, 29, 48, 73, 102, 139, 102, 137, 102, 73, 50, 31, 14, 29, 16, 7]
    for when in Z["WHEN"]:
        paths = {}
        pairs = (("9", records["67"]["9/9/" + when]), ("control", extra["108/" + when]))
        for name, row in pairs:
            books = S["check_launch"](chart, row, when, when == "early", 23, route)
            assert C["entries"](chart, books, 16)[11:14] == [29, 33, -7]
            edges = B["histories"](chart, books, (area - {3}) | {108}, when=when)
            left = [7, 18, 7, 0, 7, 16, 33, 52, 79] + LOOPS[name] + [52, 35, 52, 33, 16, 7]
            paths[name] = branch(edges, left), branch(edges, right)
        assert C["entries"](chart, books, 79)[:6] == [52, -108, 108, -110, 110, -52]
        assert paths["9"][1] == paths["control"][1]
        assert diff(paths["control"][0], paths["9"][0]) == gap


def check():
    chart, area, _, _, records, _ = Z["inputs"]()
    cal, step = M["calibration"](chart, area, records)
    cases = P["new_cases"](chart, "weight", WEIGHT)
    plain = S["load"](S["PEER"].parent / "books.json.gz", ORIGINAL)
    route = json.loads((S["PEER"].parent / "forecast.json").read_text())["source"]
    assert cases.keys() == LOOPS.keys() | {"plain"}
    assert cases["plain"]["books"] == plain["source"] and not cases["plain"]["paid"]
    t, x = {}, {}
    for key, row in cases.items():
        label, path, t[key], x[key] = read(chart, row["books"])
        assert label == key
        extra = [] if key == "plain" else (
            [16, 33, 52, 79] + LOOPS[key] + [52, 35, 52, 33, 16, 7, 18, 7])
        assert path == route[:5] + extra + route[5:]
        mount(chart, row)
        prices(chart, row, path)
    for k in LOOPS:
        delta = diff(t[k], t["7"])
        assert delta == diff(x[k], x["7"])
        if k != "control":
            assert cal.implies(diff(delta, step, int(k)-7))

    assert not boundary(step)
    for duration in t.values():
        assert boundary(duration) == {(27, 12, b""): -1, (5, 12, b"\x05\x01"): 1}
    gap = diff(t["control"], t["9"])
    assert not boundary(gap)
    assert len(gap) == 10 and sum(gap.values()) == 0 and not cal.implies(gap)
    # A passage found only on this control can be lengthened by shifting the
    # downstream dates of this single chain. The old timing area excludes 108.
    assert 108 not in area
    assert [v for k, v in gap.items() if k[:2] == (52, 79) and k[3] == 108] == [1]
    bridge(chart, area, records, route, gap)

    def witness(row, shift):
        def phase(p, u):
            return 2*chart[u][1].index(p) + shift*((p, u) == (5, 12))

        return sum(n*(16 + phase(k[1], k[3]) - phase(k[0], k[1])) for k, n in row.items())

    for shift in (0, 1):
        assert witness(step, shift) == 32
        for k, duration in t.items():
            assert witness(duration, shift) == 16*len(duration) - 4 + shift
        assert witness(gap, shift) == 0
    print("Six purchases, 28 work comparisons. The separate meeting resolves the equal-count control.")
    return t


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:]:
        raise SystemExit("Enable assertions. No arguments needed.")
    check()
