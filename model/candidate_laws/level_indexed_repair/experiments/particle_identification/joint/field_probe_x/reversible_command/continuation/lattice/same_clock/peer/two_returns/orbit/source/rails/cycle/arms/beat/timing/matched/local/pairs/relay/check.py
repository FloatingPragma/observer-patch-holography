"""What can all twelve payment books date without a service clock?"""

from collections import defaultdict
from graphlib import TopologicalSorter
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
PAIR = run_path(str(HERE.parent / "check.py"))
P, H, C, M, D = 0, 1, 6, 7, 8


def graph(lab, row):
    """Message edges and local order only. Vertices use one-based entry numbers."""
    send, receive = defaultdict(list), defaultdict(list)
    credit = {}
    before = defaultdict(list)
    after = defaultdict(list)
    ids = lab["ids"]
    for u, w in enumerate(row["words"]):
        count = 0
        for j, t in enumerate(bytes.fromhex(w), 1):
            event = (u, j)
            count += t >= 3
            credit[event] = count
            if j > 1:
                before[event].append((u, j - 1))
            if t >= 3:
                v = ids.index(lab["priority"][u][t - 3])
                receive[v, u].append(event)
            else:
                v = lab["near"][u][t]
                if v in ids:
                    send[u, ids.index(v)].append(event)
    assert send.keys() == receive.keys()
    links = {}
    for edge, out in send.items():
        for k, (a, b) in enumerate(zip(out, receive[edge], strict=True), 1):
            links[(*edge, k)] = a, b
            before[b].append(a)
    order = list(
        TopologicalSorter({event: before[event] for event in credit}).static_order()
    )
    for target, events in before.items():
        for source in events:
            after[source].append(target)
    return links, credit, before, after, order


def reach(start, edges):
    pending = [start]
    seen = set()
    while pending:
        for v in edges[pending.pop()]:
            if v not in seen:
                seen.add(v)
                pending.append(v)
    return seen


def fits(order, before, anchors):
    """Strict ordering of the dated events suffices, by density between fixed dates."""
    latest = {}
    for event in order:
        limit = max((latest[q] for q in before[event]), default=-1)
        if event in anchors and anchors[event] <= limit:
            return False
        latest[event] = anchors.get(event, limit)
    return True


def check(lab, prior, row, fuel):
    # Calibration uses P's earlier contacts on a fully funded copy.
    gap = PAIR["contact"](lab, prior, H, 10)[0] - PAIR["contact"](lab, prior, H, 9)[0]
    assert gap in (1, 2, 3)
    link, credit, before, after, order = graph(lab, row)
    issue = link[H, D, 449][0]
    earlier = reach(issue, before)
    later = reach(issue, after)
    # The two books themselves supply these stamps. Recover each hop by contact rank.
    path = [(P, H, 447), (H, C, 447), (C, M, 196), (M, C, 75), (C, H, 197), (H, P, 450)]
    legs = [link[e] for e in path]
    assert all(b[0] == c[0] and b[1] < c[1] for (_, b), (c, _) in zip(legs, legs[1:]))
    assert [
        credit[legs[i][j]] for i, j in [(0, 0), (2, 1), (3, 0), (4, 0), (5, 1)]
    ] == [782, 222, 222, 590, 788]
    assert row["7"][1][221] == 782 and row["7"][0].index(222) == 787
    echo = link[C, H, 197][1]
    short = fuel == 533
    assert (echo in earlier) == short and (echo in later) == (not short)
    bounds = []
    for u in P, C, M:
        a = max(e for e in earlier if e[0] == u)
        b = min(e for e in later if e[0] == u)
        bounds.append((a[1], b[1], credit[a], credit[b]))
    assert bounds == (
        [(2135, 2138, 787, 788), (1181, 1182, 590, 591), (446, 449, 222, 224)]
        if short
        else [(2129, 2138, 784, 788), (1175, 1182, 587, 591), (440, 449, 219, 224)]
    )
    assert link[P, H, 450][0] == (P, 2135)
    assert link[C, H, 197][0] == (C, 1181) and link[H, C, 450][1] == (C, 1182)
    # P gives each of its receipts one tick. Work in twelfths, allowing a
    # common 1/12 transit for the two H to P payments as a feasibility witness.
    anchors = {v: 12 * credit[v] for _, v in link.values() if v[0] == P}
    for j, last in ((9, 18), (449, 788)):
        a, b = link[H, P, j]
        c, d = link[H, P, j + 1]
        assert credit[d] == last and credit[d] - credit[b] == gap
        start = 12 * credit[b] - 1
        anchors.update(
            {a: start, link[H, C, j][0]: start + 4 * gap, c: start + 12 * gap}
        )
    for slot in (8, 9, 10):
        for j in (9, 449):
            anchors[link[H, D, j][0]] = anchors[link[H, P, j][0]] + slot * gap
        predicted = not (short and gap == 3 and slot == 8)
        assert fits(order, before, anchors) == predicted
        if not predicted:
            # Remove only the late slot constraint. The earlier spacing still fits.
            anchors.pop(issue)
            assert fits(order, before, anchors)
    return gap


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Keep assertions.")
    load = PAIR["BASE"]["load"]
    panels = load(HERE.parent / "pairs.json.gz", PAIR["PAIRS"])
    cuts = load(HERE.parent / "cut.json.gz", PAIR["CUT"])
    counts = []
    for (lab, ordinary), cases in zip(panels, cuts, strict=True):
        for code in PAIR["CODES"]:
            for fuel in (534, 533):
                gap = check(lab, ordinary[code], cases[f"{fuel}/{code}"], fuel)
                counts.append((fuel, gap))
        print(lab["ids"][H], lab["priority"][P], gap)
    assert len(counts) == 32 and counts.count((533, 3)) == 4
    print("32 order checks, 16 paired reversals. Two placements of D fit all.")
