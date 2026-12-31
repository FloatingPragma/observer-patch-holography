"""Test both constant-period proposals against the complete release order."""

from collections import defaultdict, Counter, deque
from fractions import Fraction
from functools import lru_cache
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
B = run_path(str(HERE / "dual_read.py"))
D, L, T, I, U, W = (B[k] for k in ("D", "L", "T", "I", "U", "W"))
PEER = HERE.parents[5] / (
    "source_cone_geometry/free_release/ow26_closure/enclosed_current/"
    "free_path/source_bearing/nested_echo/ordinary_passage/clock_sweep/higher_dose/"
    "signed_clock/source_transfer/source_reading/adjacent_response/same_flight_prices/"
    "work_chart/turnaround/interval_clocks/carried_source/peer_turn/period_ratio.py"
)
peer = run_path(str(PEER))


def predecessors(chart, books):
    """For every entry, find the last causally prior U and W receipt."""
    links = B["A"]["C"]["tickets"](chart, books)
    successors = defaultdict(list)
    degree, marks = {}, {}
    readings = {U: [], W: []}
    for addr, word in books.items():
        u = int(addr)
        for j, op in enumerate(bytes.fromhex(word)):
            e = u, j
            degree[e] = int(j > 0) + int(op >= 3)
            if j:
                successors[u, j-1].append(e)
            if op >= 3 and u in readings:
                marks[e] = len(readings[u])
                readings[u].append((e, chart[u][1][op-3]))
    for (p, u), entries in links.items():
        for i, j in entries:
            successors[p, i].append((u, j))

    last = dict.fromkeys(degree, (-1, -1))
    ready = deque(e for e, n in degree.items() if not n)
    done = 0
    while ready:
        e = ready.popleft()
        done += 1
        a, b = last[e]
        if e in marks:
            if e[0] == U:
                a = marks[e]
            else:
                b = marks[e]
        for f in successors[e]:
            i, j = last[f]
            last[f] = max(i, a), max(j, b)
            degree[f] -= 1
            if degree[f] == 0:
                ready.append(f)
    assert done == len(last)
    return readings, last


def frontier(readings, last, source_only=True, limit=None):
    selected = {}
    for u, p in ((U, D), (W, L)):
        selected[u] = [(i, e) for i, (e, v) in enumerate(readings[u]) if not source_only or p == v][:limit]
    # U and W have strictly increasing dates. Only the last preceding
    # receipt at the other station adds a constraint at each mark.
    lower, upper = [], []
    for j, (_, e) in enumerate(selected[W]):
        i = sum(index <= last[e][0] for index, _ in selected[U])-1
        if i >= 0:
            lower.append((i, j))
    for i, (_, e) in enumerate(selected[U]):
        j = sum(index <= last[e][1] for index, _ in selected[W])-1
        if j >= 0:
            upper.append((i, j))
    return tuple(lower), tuple(upper)


@lru_cache(None)
def bounds(lower, upper):
    lo, hi, clash = peer["period_interval"](lower, upper)
    return lo[0], hi[0], clash

def observations(stage="exit"):
    for sig, experiment in B["load"](stage).items():
        if not sig.startswith("10/"):
            continue
        for key, group in experiment["trials"].items():
            for case, run in group["books"].items():
                n, l, i, mode, f, s = case.split("/")
                if n == "0" or l == "0":
                    continue
                chart = {int(k): pair[:2] for k, pair in experiment["chart"][key].items()}
                for u, rev in ((T, f), (I, s)):
                    if rev == "1":
                        chart[u] = [chart[u][0], chart[u][1][::-1]]
                yield (sig, key, case), chart, run["books"]

def inside(interval, rate):
    lo, hi, conflict = interval
    return conflict is None and lo < rate and (hi is None or rate < hi)


def origin(lower, upper):
    """Allow unit periods at both observers. Return the open offset interval."""
    return max(i-j for i, j in lower), min(i-j for i, j in upper)


def crosscheck(chart, books, expected):
    """Independent traversal by the original peer reader on a relabelled chart."""
    assert "12" not in books and "16" not in books

    def name(u):
        return {U: 12, W: 16}.get(u, u)

    roster = {str(name(u)): [[name(v) for v in side] for side in pair] for u, pair in chart.items()}
    pages = {str(name(int(k))): w for k, w in books.items()}
    lower, upper, _ = peer["receipt_order"](pages, roster)
    assert bounds(tuple(lower), tuple(upper)) == expected


def check():
    # Failed 5/4 transfers, failed equal driver periods, failed equal
    # periods on all receipts, impossible affine clocks on all receipts.
    expected = {
        "exit": (0, 384, 520, 0),
        "holdout": (96, 192, 384, 0),
        "guard": (432, 192, 528, 48),
    }
    clock = Fraction(5, 4)
    examples = {}
    for stage, counts in expected.items():
        failures = Counter()
        widths = []
        first = set()
        for key, chart, books in observations(stage):
            readings, last = predecessors(chart, books)
            # Every tested three-gap span also contains three receipt gaps.
            end = []
            for u, p in ((U, D), (W, L)):
                indices = [i for i, (_, payer) in enumerate(readings[u]) if payer == p]
                assert indices[6] - indices[3] == 3
                end.append(len(indices))
            assert min(end) >= 15
            raw = bounds(*frontier(readings, last, False))
            selected = bounds(*frontier(readings, last))
            widths.append(selected)
            failures["guess"] += not inside(selected, clock)
            failures["unit"] += not inside(selected, 1)
            failures["all"] += not inside(raw, 1)
            failures["empty"] += raw[2] is not None or raw[0] >= raw[1]
            early = frontier(readings, last, limit=14)
            assert origin(*early) == (-2, 2)
            assert bounds(*early) == (Fraction(7, 11), Fraction(11, 7), None)
            first.add(origin(*frontier(readings, last, limit=15)))
            assert inside(bounds(*frontier(readings, last, limit=min(end))), 1)
            if stage == "exit" and key[:2] == ("10/1", "0/0") and key[2].endswith("/0/vacant/0/0"):
                crosscheck(chart, books, raw)
                examples[key[2][:5]] = raw
        assert len(widths) == 768
        assert tuple(failures[k] for k in ("guess", "unit", "all", "empty")) == counts
        lower = max(lo for lo, _, _ in widths)
        upper = min(hi for _, hi, _ in widths)
        assert all(conflict is None for _, _, conflict in widths)
        assert (lower, upper) == {
            "exit": (Fraction(6, 5), Fraction(22, 17)),
            "holdout": (1, Fraction(19, 16)),
            "guard": (1, Fraction(10, 9)),
        }[stage]
        if stage == "holdout":
            assert (0, 2) in first
        print(stage, "common selected-period interval", lower, upper, "5/4 misses", failures["guess"])
    assert examples["29/23"] == (Fraction(14, 11), Fraction(7, 5), None)
    assert examples["26/27"] == (Fraction(22, 23), Fraction(28, 23), None)


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:]:
        raise SystemExit("Enable assertions. No arguments needed.")
    check()
