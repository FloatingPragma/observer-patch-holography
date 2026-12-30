"""Does a phase calibration that fits the registered flight transfer to two other doors?"""

from collections import Counter
from fractions import Fraction as F
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
LOCAL = run_path(str(HERE / "read.py"))
FLIGHT = LOCAL["FLIGHT"]
OLD = run_path(str(FLIGHT / "read.py"))


def compatible(a, b):
    """Set 5's dates to t and 7's to offset + k*t; eliminate their relative origin."""
    lo_date, hi_date = [], []
    for ia, ta in a:
        for ib, tb in b:
            (lo_date if ia < ib else hi_date).append((ta, tb))
    lo, hi = F(0), None
    for left, lslope in lo_date:
        for right, rslope in hi_date:
            delta, slope = right - left, rslope - lslope
            if slope == 0:
                if delta <= 0:
                    return False
            elif slope > 0:
                bound = F(delta, slope)
                hi = bound if hi is None else min(bound, hi)
            else:
                lo = max(lo, F(delta, slope))
    return hi is None or lo < hi


def test():
    load = LOCAL["load"]
    bank = load(FLIGHT.parent / "books.json.gz")
    old = load(FLIGHT / "books.json.gz")
    _, _, roster, sink, _ = OLD["P"]["PRIOR"]["input_opening"]()
    roster.update(
        {int(u): chart for u, chart in (bank["enrolled"] | old["roster"]).items()}
    )
    route = OLD["BASE"]["P"]["FREE_READ"]["recorded_route"]
    ripe = 0
    matches = Counter()
    outcomes = Counter()
    for key, flights in old["flights"].items():
        for launch, books in flights.items():
            path, _ = route(int(launch), books, roster, sink)
            visits = {
                h: [i for i, v in enumerate(path[1:], 1) if v == h][:4] for h in (5, 7)
            }
            if min(map(len, visits.values())) < 4:
                continue
            ripe += 1
            clocks = {}
            for h, arrivals in visits.items():
                phase = 0
                times = []
                for i in arrivals:
                    times.append((i, phase))
                    if i != arrivals[-1]:
                        phase += 3 if path[i + 1] == 0 else 1
                clocks[h] = times
            outcomes[compatible(clocks[5], clocks[7])] += 1
            for u, v in ((5, 7), (7, 5)):
                a, b, c, d = visits[u]
                e, f, g, h = visits[v]
                if a < e < f < g < b < c < d < h:
                    # One issue in each interval. Verify a full three-door turn
                    # from the actual paid words at each employer.
                    for buyer in (u, v):
                        assert {path[i + 1] for i in visits[buyer][:3]} == set(
                            roster[buyer][0]
                        )
                    first, last = path[a + 1], path[g + 1]
                    pair = (first, last) if u == 5 else (last, first)
                    matches[pair] += 1
                    funding = bank["cases"][key]["funding"]
                    if funding == {"5": 4, "12": 5, "25": 5} and launch == "52":
                        assert (u, v) == (7, 5) and pair == (14, 16)
                        assert visits == {5: [13, 15, 17, 95], 7: [9, 77, 89, 91]}
                        assert path[a - 1] == 16 and path[g - 1] == 12
                        assert not compatible(clocks[5], clocks[7])
    assert sum(map(len, old["flights"].values())) == 436 and ripe == 22
    assert matches == {(0, 0): 6, (14, 16): 2}
    assert outcomes == {True: 17, False: 5}
    # Normalize each positive three-door table to one at its own home. The
    # first inequality needs 5→0 plus 7→0 > 1. The second needs 5→14 plus
    # 7→16 > 1. At each home these are distinct members of one positive triple.
    assert set(roster[5][0]) == {0, 12, 14} and set(roster[7][0]) == {0, 16, 18}
    print("Eligible flights with four receipts at each home:", ripe)
    print("Shared receiver 3:1:1 fits / fails:", outcomes[True], outcomes[False])
    print("Six flights need p5(0)+p7(0)>1. Two others need p5(14)+p7(16)>1.")
    return outcomes


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    test()
