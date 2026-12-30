"""Test transfer from the source preparation that immediately precedes the paid flight."""

from collections import defaultdict
from fractions import Fraction
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
READ = run_path(str(HERE / "read.py"))
PREP = READ["READ"]["PREP"]


def source_order():
    base, free = PREP["BASE"], PREP["FREE"]
    load = base["load_file"]
    key = "202/1477"
    archive = load(free.parent / "books.json.gz")[key]
    near = load(free.parent / "projected/neighbours.json.gz")[key]
    pages = base["source_pages"](archive, near, 5, 96)
    training = load(free / "training.json.gz")[key]
    roster = {int(k): v for k,v in training["roster"].items()}
    stock, _ = base["starting_survey"](training, roster, archive["sink"])
    record = {"books": pages, "grants": {"5": [[0,96]]}}
    check = run_path(str(HERE.parent / "clock_sweep/higher_dose/check.py"))
    pay, got = check["tickets"](record, stock, roster, archive["sink"])
    after, marks = defaultdict(set), defaultdict(list)
    for key, tape in pages.items():
        u = int(key)
        for i, op in enumerate(bytes.fromhex(tape), 1):
            after[u,i]
            if i > 1:
                after[u,i-1].add((u,i))
            if op >= 3:
                marks[u].append((u,i))
    for edge, (i, _) in pay.items():
        u, v, _ = edge
        after[u,i].add((v,got[edge][0]))
    return after, marks


def reachable(graph, event):
    seen = set()
    stack = list(graph[event])
    while stack:
        nxt = stack.pop()
        if nxt not in seen:
            seen.add(nxt)
            stack.extend(graph[nxt])
    return seen


def rates(graph, marks, u, v):
    # In units of u's period, date receipt i at u by i and receipt j at v
    # by origin + k*j. Eliminate the free origin using every signed chain.
    reach = {x: reachable(graph,x) for h in (u,v) for x in marks[h]}
    lower, upper = [], []
    for a, x in enumerate(marks[u],1):
        for j, y in enumerate(marks[v],1):
            if y in reach[x]:
                lower.append((a,j))
            if x in reach[y]:
                upper.append((a,j))
    low = Fraction(0)
    high = None
    for a,j in lower:
        for b,k in upper:
            if j == k:
                assert a < b
            else:
                endpoint = Fraction(b-a,k-j)
                if k < j:
                    low = max(low,endpoint)
                else:
                    high = endpoint if high is None else min(high,endpoint)
    return low, high, reach


def ordered(reach, marks, events):
    return all(marks[v][j-1] in reach[marks[u][i-1]]
               for (u,i),(v,j) in zip(events,events[1:]))


def main():
    if not __debug__:
        raise SystemExit("Enable assertions.")
    source, sm = source_order()
    flight, fm, _ = READ["records"]()
    lo, hi, r = rates(source, sm, 56, 79)
    assert (lo, hi) == (Fraction(7,8),1)
    assert ordered(r, sm, [(79,1),(56,5),(56,12),(79,9)])
    assert ordered(r, sm, [(56,12),(79,9),(79,10),(56,13)])
    lo, hi, r = rates(flight, fm, 56, 79)
    assert (lo, hi) == (1,None)
    assert ordered(r, fm, [(79,1),(56,1),(56,2),(79,2)])
    lo, hi, r = rates(source, sm, 56, 52)
    assert (lo, hi) == (Fraction(3,5),Fraction(3,7))
    assert ordered(r, sm, [(52,8),(56,6),(56,9),(52,13)])
    assert ordered(r, sm, [(56,3),(52,1),(52,8),(56,6)])
    # Both references whose intervals enclose all 35 arrivals, paired with
    # either reference whose full interval is interior to the first gap.
    for u, v, expected in ((37,52,(Fraction(1,2),Fraction(1,4))),
                           (37,79,(Fraction(5,8),Fraction(7,9)))):
        assert rates(source, sm, u, v)[:2] == expected
        assert rates(flight, fm, u, v)[:2] == (1,None)
    print("The source purchase alone admits 7/8 < period79/period56 < 1. "
          "The flight alone admits 1 < period79/period56, with no finite upper bound. "
          "A fixed relative calibration across the source and flight fails.")
    print("The earlier source receipts at 52 and 56 alone require period52/period56 "
          "both >3/5 and <3/7 under an affine interpretation. Their source traffic "
          "cannot supply a uniform independent clock calibration.")


if __name__ == "__main__":
    main()
