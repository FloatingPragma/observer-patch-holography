"""Resolve the watcher reports, compare the protected flight and bracket its two receipts."""

from graphlib import TopologicalSorter
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
MAIN = run_path(str(HERE.parent / "read.py"))
LIVE = run_path(str(HERE.parents[1] / "live_read.py"))
load, graph = MAIN["load"], LIVE["graph"]
SOURCE = HERE.parents[6]
H = 258


def bound(parents, marks, events):
    low, high = LIVE["GRAPH"]["project"](parents, marks)
    return [(low.get(n, 0), high.get(n)) for n in events]


def dated_witness(parents, marks, events, slots):
    parents = {k: v.copy() for k, v in parents.items()}
    for node, i in zip(events, slots, strict=True):
        parents[node].add(marks[i - 1])
        parents[marks[i]].add(node)
    order = list(TopologicalSorter(parents).static_order())
    pilot = set(marks)
    count = 0
    dates = {}
    for n in order:
        count += n in pilot
        if n in events:
            dates[n] = count
    assert [dates[n] for n in events] == slots


def flight_prefix(cut, path, chart, k):
    # Causal separation: when the jth science transfer can occur, paid work
    # launched at K cannot have reached its receiver even with one head start.
    dist = MAIN["R"]["distances"](chart, [k])
    for j, h in enumerate([H] + [v for _, _, v in path]):
        assert dist[h] > j + 1
    expected = {}
    for h, door, v in path:
        expected.setdefault(h, []).append(door)
        expected.setdefault(v, []).append(3 + chart[v][1].index(h))
    for h, ops in expected.items():
        page = bytes.fromhex(cut[str(h)])
        assert [b % 8 for b in page] == ops
        assert not any(b & 32 for b in page)  # no K label through the measured cut


def inspect(book, shot, chart, old):
    k, r = book["k"], book["r"]
    corridor = book["route"]
    parents, pages = graph(shot["words"])
    pilot_port = 3 + chart[r][1].index(k)
    marks = [(r, i) for i, w in enumerate(pages[r], 1) if w % 8 == pilot_port]
    assert all(pages[r][i - 1] & 32 for _, i in marks)
    armed = not shot["mute"]
    cal = shot["mode"] == "cal"
    gate = shot["gate"]
    if not cal:
        path = old[: 2 if gate == 1 else 14]
        flight_prefix(shot["cuts"][0], path, chart, k)
    port = 3 + chart[r][1].index(corridor[-2])
    bit = 16 if cal else 8
    reports = [(r, i) for i, w in enumerate(pages[r], 1) if w % 8 == port and w & bit]
    if not armed:
        assert not reports and len(marks) == 42
        return
    assert reports
    root = shot["received"][0]
    assert root[0] == (r if cal else H)
    chain = list(reversed(corridor)) + corridor[1:] if cal else corridor
    assert [v[0] for v in shot["received"]] == chain
    assert len(shot["funded"]) == len(chain) - 1
    previous_issue = None
    for j, (h, deb, cre) in enumerate(shot["received"]):
        d0, c0 = book["clocks"][str(h)]
        cut = (deb - d0) + (cre - c0)
        if j == 0:
            if cal:
                assert marks[gate - 1][1] <= cut
            else:
                assert pages[h][cut - 1] % 8 == 3 + chart[H][1].index(293)
                assert cre - c0 == gate
        if j > 0:
            bit = 8 if not cal or j <= (len(corridor) - 1) else 16
            receive = 3 + chart[h][1].index(chain[j - 1])
            # Several senders can arrive in this local receiving visit; the
            # laboratory triggers after the visit. Recover the named payer.
            i = cut
            while i > 0 and pages[h][i - 1] % 8 >= 3:
                if pages[h][i - 1] % 8 == receive and pages[h][i - 1] & bit:
                    break
                i -= 1
            assert i > 0 and pages[h][i - 1] % 8 == receive and pages[h][i - 1] & bit
            assert previous_issue in parents[(h, i)]
            if j == len(chain) - 1:
                assert (h, i) == reports[0]
        if j < len(chain) - 1:
            assert shot["funded"][j] == [h, deb + cre]
            burst = pages[h][cut : cut + 3]
            assert len(burst) == 3 and sorted(b % 8 for b in burst) == [0, 1, 2]
            send = chart[h][0].index(chain[j + 1])
            expected_bit = 8 if not cal or j < len(corridor) - 1 else 16
            (outward,) = [
                i for i, w in enumerate(burst, 1) if w % 8 == send and w & expected_bit
            ]
            previous_issue = h, cut + outward
    n = sum(i < reports[0][1] for _, i in marks)
    assert len(marks) > n and marks[n - 1][1] < reports[0][1] < marks[n][1]
    if cal:
        assert n - gate == len(corridor) - 1 == 15
    else:
        assert n == {1: 9, 4: 15}[gate]
    report_credit = book["clocks"][str(r)][1] + sum(
        w % 8 >= 3 for w in pages[r][: reports[0][1]]
    )
    assert (
        report_credit
        == {
            ("science", 1): 2821,
            ("science", 4): 2831,
            ("cal", 2): 2844,
            ("cal", 8): 2854,
        }[shot["mode"], gate]
    )
    print(shot["mode"], gate, "watcher credit", report_credit, "pilot", n)
    if not cal and gate == 4:
        at = [(H, i) for i, w in enumerate(pages[H], 1) if w % 8 >= 3]
        events = [at[0], at[3]]
        assert bound(parents, marks, events) == [(0, 16), (0, 16)]
        dated_witness(parents, marks, events, [1, 1])
        dated_witness(parents, marks, events, [1, 7])
        # On the other independent observer's own ordinary (science-driven)
        # receipt clock the ordered free flight supplies three interior ticks.
        observer = 293
        credits = [
            (observer, i) for i, w in enumerate(pages[observer], 1) if w % 8 >= 3
        ]
        lo, hi = LIVE["GRAPH"]["project"](parents, credits)
        assert (lo[events[0]], lo[events[1]]) == (1, 4)
        assert (hi[events[0]], hi[events[1]]) == (2, 5)


def run():
    book = load(HERE / "watch.json.gz")
    source = load(SOURCE / "late.json.gz")["2"]
    chart = {int(h): v for h, v in source["chart"].items()}
    q = load(HERE.parent / "books.json.gz")["cases"]["direct"]["flights"]["258"]
    old, _ = MAIN["R"]["flight"](q, H, chart, source["sink"])
    assert old[1] == old[13] == (293, 0, H)
    assert [old[j][1] for j in (2, 14)] == [0, 0]
    # The uninstrumented path has the same three interior 293 receipts.
    pm, pg = graph(q)
    events = [(H, i) for i, w in enumerate(pg[H], 1) if w % 8 >= 3]
    measured = [(293, i) for i, w in enumerate(pg[293], 1) if w % 8 >= 3]
    assert bound(pm, measured, [events[0], events[3]]) == [(1, 2), (4, None)]
    for shot in book["shots"].values():
        inspect(book, shot, chart, old)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    run()
