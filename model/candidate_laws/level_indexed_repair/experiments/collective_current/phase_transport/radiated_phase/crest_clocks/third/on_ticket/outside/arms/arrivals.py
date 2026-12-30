"""Audit the sealed forecasts against the actual first copies, including the failures."""

from collections import Counter
import json
import lzma
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
LAB = run_path(str(HERE / "nearby.py"))
CLOCK = run_path(str(HERE / "dates.py"))
F, R = LAB["F"], LAB["R"]
EAST = CLOCK["EAST"]


def score(unmarked, shots, predictions):
    assert set(shots) == set(LAB["WAITS"])
    sites = LAB["neighbourhood"](unmarked, 4)
    assert set(sites[EAST][0]) <= sites.keys()
    clocks = CLOCK["Receiver"](sites)
    for lag, wait in enumerate(LAB["WAITS"]):
        row = shots[wait]
        assert all(LAB["LAB"]["book"](unmarked, u) == b for u, b in CLOCK["stripped"](row).items())
        observed = {u: CLOCK["arrivals"](LAB["LAB"]["book"](row, u))
                    for u in (F, CLOCK["WEST"], EAST)}
        assert len(row["authored"]) == 4
        authors = {b: (u, n) for u, b, n in row["authored"]}
        for i in range(2):
            write, answer, deliveries = predictions[f"{wait}/{i}"]
            req, resp = 1 << i, 4 << i
            assert authors[req] == (F, write) and authors[resp] == (R, answer)
            for bit, (u, j, v, t, credit, span, proved, trail) in zip(
                (req, req, resp, resp, resp), deliveries, strict=True
            ):
                assert proved
                assert observed[u][bit] == (t, v, j, credit)
            a, b = (observed[EAST][bit][0] for bit in (req, resp))
            witnessed = all(list(clocks.replies(EAST, j)) for j in range(a, b))
            yield lag, i, b - a, witnessed


def possible_exit(panel, incoming, depth):
    """Can immediate issues take this bit outside in depth + 1 payments?"""
    receiver = CLOCK["Receiver"](panel)
    frontier = {incoming}
    for _ in range(depth + 1):
        more = set()
        for v, u, n in frontier:
            i = receiver.arrival[v, u, n]
            for w, m in receiver.issue[u, i].items():
                if w is None:
                    continue
                if w not in panel:
                    return True
                more.add((u, w, m))
        frontier = more
    return False


def smaller(row, full, depth):
    """Only records inside the smaller neighbourhood enter these forecasts."""
    panel = LAB["neighbourhood"](row, depth)
    assert not set(row["launches"]).intersection(panel)
    assert len(panel) == {3: 24, 4: 38, 5: 54}[depth]
    copies = LAB["Copies"](panel)
    local = LAB["forecast"](row, depth)
    counts = Counter()
    for key, (write, answer, deliveries) in local.items():
        w, a, reference = full[key]
        assert (write, answer) == (w, a)
        for k, (item, expected) in enumerate(zip(deliveries, reference, strict=True)):
            u, _, _, _, _, span, _, _ = item
            # Every outside detour needs depth+1 outward payments and at
            # least the inward distance from the first excluded station.
            seen = {u}
            inward = 0
            while seen <= panel.keys():
                neighbours = {v for h in seen for v in panel[h][1] if v is not None}
                assert neighbours - seen
                seen.update(neighbours)
                inward += 1
            floor = depth + 1 + inward
            if span == floor:
                author = (F, write) if k < 2 else (R, answer)
                if not possible_exit(panel, copies.ticket(*author), depth):
                    floor += 1
            certified = span is not None and 0 < span < floor
            match = item[:5] == expected[:5]
            assert match or not certified
            counts[certified, match] += 1
    return counts


def trace(row, origin, entry, route):
    """Where do successive local first copies gain extra passages?"""
    panel = LAB["neighbourhood"](row, 5)
    copies = LAB["Copies"](panel)
    paths = LAB["LAB"]["Paths"](panel)
    first, chain = copies.first(origin, entry)
    assert chain[route[-1]] == list(route)
    spans, contacts = [], []
    for u, v in zip(route, route[1:]):
        old = copies.ticket(u, first[u])
        new = copies.ticket(v, first[v])
        assert new[:2] == (u, v)
        spans.append(paths.length(old, new))
        contacts.append(new[2])
    return spans, contacts


def challenge(rows, marked):
    for rev in (0, 1):
        narrow, wide = (f"{r}/{rev}/6" for r in (64, 70))
        route = (R, 62739, 62748, EAST)
        assert trace(rows[narrow], R, 102, route) == ([5, 1, 3], [18, 18, 20])
        assert trace(rows[wide], R, 102, route) == ([3, 1, 1], [18, 18, 19])
        for u, length in ((F, 103), (R, 103), (EAST, 613)):
            a, b = [LAB["LAB"]["book"](rows[k], u)[2] for k in (narrow, wide)]
            assert a[:length] == b[:length] and a[length] != b[length]
        for k, last in ((narrow, 39), (wide, 37)):
            fourth = marked[k]["fourth"]
            assert fourth["authored"][-2:] == [[F, 2, 81], [R, 8, 102]]
            receive = CLOCK["arrivals"](LAB["LAB"]["book"](fourth, EAST))
            assert (receive[2][0], receive[8][0]) == (29, last)
        for radius in (64, 70):
            short = rows[f"{radius}/{rev}/2"]
            assert trace(short, R, 46, (R, 62739, 63116, 63119, 63114, 63205, 63206))[0] == [1]*6


def check():
    rows = LAB["load"]()
    assert all(len(row["books"]) == 150 for row in rows.values())
    predictions = {k: LAB["forecast"](row) for k, row in rows.items()}
    assert LAB["digest"](predictions) == LAB["COMMITMENT"]
    marked = json.loads(lzma.decompress((HERE / "arrivals.json.xz").read_bytes()))
    assert set(rows) == set(marked) == {
        f"{r}/{v}/{gap}" for r in (64, 70) for v in (0, 1) for gap in (2, 4, 6)
    }
    errors = []
    panels = {depth: Counter() for depth in (3, 4, 5)}
    for key, row in rows.items():
        for lag, i, beats, witnessed in score(row, marked[key], predictions[key]):
            assert witnessed
            if beats != 2 * lag:
                errors.append((key, lag, i, beats))
        for depth, counts in panels.items():
            counts.update(smaller(row, predictions[key], depth))
    assert sorted(errors) == [(f"64/{v}/6", 4, 1, 10) for v in (0, 1)]
    assert panels[3] == Counter({(True, True): 392, (False, True): 184, (False, False): 24})
    assert panels[4] == Counter({(True, True): 510, (False, True): 90})
    assert panels[5] == Counter({(True, True): 600})
    challenge(rows, marked)
    print("600 first copies verified. Five contacts suffice. Two of 120 wait conversions failed.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
