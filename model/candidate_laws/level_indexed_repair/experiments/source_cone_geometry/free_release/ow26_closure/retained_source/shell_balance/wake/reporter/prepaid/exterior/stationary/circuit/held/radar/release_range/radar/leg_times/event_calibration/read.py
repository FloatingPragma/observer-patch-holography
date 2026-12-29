"""Test additive local issue/receipt durations using both ends of every actual payment."""

from collections import defaultdict
from fractions import Fraction as F
from itertools import pairwise, product
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
LEGS = run_path(str(HERE.parent / "read.py"))
RADAR = LEGS["reader"]


def overlap(words, chart):
    local, _, _ = RADAR["ordered"](words, chart)
    return local, LEGS["chronology"](local)


def prefixes(local, costs, on_23=None):
    times = {}
    for h, (incoming, outgoing) in zip((27, 20), (costs[:2], costs[2:]), strict=True):
        t = 0
        for ticket in local[h]:
            step = outgoing if ticket[0] == h else incoming
            if on_23 is not None and ticket[:2] == (23, 20):
                step = on_23
            t += step
            times[h, ticket] = t
    return times


def offsets(record, costs, on_23=None):
    local, past = record
    pos = prefixes(local, costs, on_23)
    aa = [e for e in pos if e[0] == 27]
    bb = [e for e in pos if e[0] == 20]
    low = max(pos[a] - pos[b] for a in aa for b in bb if a in past[b])
    high = min(pos[a] - pos[b] for a in aa for b in bb if b in past[a])
    return low, high


def verify(record, costs, offset=None, on_23=None, fixed=None):
    local, past = record
    low, high = offsets(record, costs, on_23)
    if low >= high:
        return False
    dx = F(low + high, 2) if offset is None else offset
    assert low < dx < high
    dates = {
        e: F(t) + (dx if e[0] == 20 else 0)
        for e, t in prefixes(local, costs, on_23).items()
    }
    dates.update(fixed or {})
    assert all(dates[a] < dates[b] for b in dates for a in past[b] if a in dates)
    LEGS["extend"](past, dates)
    return True


def training(record):
    # Integer units give a unique least total positive cost on this first shot.
    for total in range(4, 8):
        solutions = []
        for rates in product(range(1, total - 2), repeat=4):
            if sum(rates) == total and verify(record, rates):
                solutions.append(rates)
        if solutions:
            assert len(solutions) == 1
            return solutions[0]
    raise AssertionError("training budget exhausted")


def impossibility(record):
    local, past = record
    a = [(27, t) for t in local[27]]
    b = [(20, t) for t in local[20]]
    chains = [(b[1], a[6], a[8], b[2]), (a[12], b[5], b[6], a[14])]
    for chain in chains:
        assert all(x in past[y] for x, y in pairwise(chain))
    assert [e[1] for e in chains[0]] == [
        (20, 27, 1),
        (27, 10, 2),
        (27, 20, 2),
        (27, 20, 2),
    ]
    assert [e[1] for e in chains[1]] == [
        (27, 20, 3),
        (20, 23, 1),
        (23, 20, 1),
        (20, 27, 2),
    ]

    def cost(i, j):
        home = i[0]
        assert i[0] == j[0]
        slab = local[home][local[home].index(i[1]) + 1 : local[home].index(j[1]) + 1]
        return sum(t[1] == home for t in slab), sum(t[0] == home for t in slab)

    for left, start, end, right in chains:
        signature = {left[0]: cost(left, right), start[0]: cost(start, end)}
        assert signature == {20: (1, 0), 27: (1, 1)}


def leg_budget(record, rates):
    local, past = record
    assert offsets(record, rates) == (4, 5)
    t = (20, 23, 1)
    u = (23, 20, 1)
    aa = [(27, e) for e in local[27]]
    bb = [(20, e) for e in local[20]]
    assert aa[3][1] == bb[0][1] == (27, 20, 1) and aa[7][1] == bb[4][1] == (20, 27, 1)
    assert bb[1][1] == t and bb[2][1] == u
    for e in ((23, t), (23, u)):
        assert [i for i, v in enumerate(aa) if v in past[e]] == [0, 1, 2, 3]
        assert [i for i, v in enumerate(aa) if e in past[v]] == [7, 8]
        assert [i for i, v in enumerate(bb) if v in past[e]] == [0, 1]
        assert [i for i, v in enumerate(bb) if e in past[v]] == [2, 3, 4, 5]
    # Any positive split of one unit between the inner three gaps is possible.
    for delta, cut1, cut2 in (
        (F(1, 10000), F(1, 100), F(3, 100)),
        (F(9999, 10000), F(97, 100), F(99, 100)),
    ):
        off = 4 + delta
        current = prefixes(local, rates)
        forward = current[20, t] + off
        assert forward - (current[20, bb[0][1]] + off) == 1
        assert current[27, aa[7][1]] - current[27, aa[3][1]] == 5
        assert current[20, u] + off - forward == 1
        assert current[20, bb[0][1]] + off - current[27, aa[3][1]] == delta
        assert current[27, aa[7][1]] - (current[20, bb[4][1]] + off) == 1 - delta
        assert verify(
            record, rates, off, fixed={(23, t): forward + cut1, (23, u): forward + cut2}
        )


def main():
    data = RADAR["load"](HERE.parents[1] / "books.json.gz")
    shots = {}
    for cut, trial in enumerate(data["rows"]["B3/0/23"]):
        for mode in ("parked", "ordinary", "released"):
            panel = trial["shots"][f"27/6/2/0/{mode}/coupon"]
            observed = RADAR["observe"](
                panel, 27, trial["target"], data["roster"], data["sources"], "B3"
            )
            assert observed["preserved"]
            shots[cut, mode] = overlap(panel["words"], data["roster"])
    rates = training(shots[0, "parked"])
    assert rates == (2, 1, 1, 1)
    leg_budget(shots[0, "parked"], rates)
    for mode in ("parked", "ordinary", "released"):
        margins = [offsets(shots[cut, mode], rates) for cut in (0, 1, 2)]
        actual = [verify(shots[cut, mode], rates) for cut in (0, 1, 2)]
        assert (
            actual
            == {
                "parked": [True, False, False],
                "ordinary": [False, True, False],
                "released": [False, True, False],
            }[mode]
        )
        print(mode, "admissible offset intervals at the three cuts:", margins)
    impossibility(shots[2, "parked"])
    # A distinct incoming-port cost can rescue the late specimen by itself.
    assert verify(shots[2, "parked"], (5, 1, 9, 1), on_23=1)
    ordinary = training(shots[0, "ordinary"])
    assert ordinary == (2, 1, 3, 1) and [
        verify(shots[cut, "ordinary"], ordinary) for cut in range(3)
    ] == [True, True, False]
    assert all(verify(shots[cut, "ordinary"], (10, 3, 14, 3)) for cut in range(3))
    controlled = RADAR["load"](HERE.parents[1] / "turnaround/books.json.gz")
    for k, item in controlled["rows"].items():
        cut = int(k)
        programs = {n: (item["prefix"], s) for n, s in item["arms"].items()}
        programs.update({n: (x["prefix"], x["shot"]) for n, x in item["relay"].items()})
        for name, (prefix, shot) in programs.items():
            records = defaultdict(str)
            for stage in (prefix, *shot["parts"][:2]):
                for h, w in stage.items():
                    records[h] += w
            obs = overlap(records, controlled["roster"])
            assert verify(obs, rates) == (cut == 2 and name == "funded")
    print(
        "The late parked shot requires the same local event costs to have both strict orderings. "
        "Of eleven target/relay interventions the fixed short-shot costs pass the late early-funded queued relay."
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
