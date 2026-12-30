"""What uniform clocks at 2 would tell us about positive leg and relay times."""

from fractions import Fraction as Q
from pathlib import Path
from runpy import run_path
import sys

PAIR = run_path(str(Path(__file__).with_name("read_pair.py")))
HERE = PAIR["HERE"]


def bracket(tape, direct):
    """Count complete intervals on each side. Never cross the exit to 11."""
    slots = [x % 8 for x in bytes.fromhex(tape)]
    start, stop, exit_at = map(slots.index, (0, 4, 1))
    assert start < stop < exit_at and slots[:start].count(direct) == 11
    marks = slots[start+1:stop].count(direct)
    if direct == 5:
        assert slots[stop+1:exit_at] == [5]
    return marks


def phases(slack):
    """A fixed launch and a fixed inlet offset for the entire panel."""
    assert 0 < min(slack) <= max(slack) < 1
    launch = (1 + max(slack)) / 2
    delay = launch - min(slack) / 2
    return launch, delay


def verify_order(tape, direct, offset, launch, arrival):
    """Date every entry through the last clock receipt before 2 next pays 11."""
    slots = [x % 8 for x in bytes.fromhex(tape)]
    phase = slots.index(8-direct) + int(direct == 5)
    dates = {0: [launch], 4: [arrival]}
    for inlet in (3, 5):
        cycle = range(1, 91) if inlet == direct else range(phase, 91, 3)
        dates[inlet] = [k + (offset if inlet == 5 else 0) for k in cycle]
    last = -1
    for op in slots[:slots.index(1)]:
        now = dates[op].pop(0)
        assert last < now
        last = now
    assert not dates[0] and not dates[4]
    # The next issue can follow the whole group of return receipts.
    assert last < dates[direct][0]


def verify(rows, books, slack, relay=None):
    """A point of the feasible region, with the observed slow gears kept exact."""
    launch, offset = phases(slack.values())
    start = 11 + launch
    for order, ((code, _), route) in rows.items():
        d = code[0]
        stop = start + d - slack[d]
        assert 11 + d < stop < 11 + d + offset
        if relay is not None:
            leg, wait = relay
            assert leg > 0 and wait > 0
            assert start + (len(route)-1)*leg + (len(route)-2)*wait == stop
        row = books["/".join(map(str, order))]
        for name, inlet in (("1", 3), ("11", 5)):
            verify_order(row[name]["words"]["2"], inlet, offset, start, stop)


def check():
    rows = PAIR["check"]()
    raw = PAIR["PRE"]["load"](HERE / "paired.json.gz")
    counts = set()
    for order, ((code, _), route) in rows.items():
        row = raw["/".join(map(str, order))]
        d = bracket(row["1"]["words"]["2"], 3)
        assert d == bracket(row["11"]["words"]["2"], 5) + 1 == code[0]
        assert 2*d == len(route)-1
        counts.add(d)
    assert (len(counts), min(counts), max(counts)) == (27, 1, 43)
    n = max(counts)
    # D(d) = dW - H, W = twice (leg + wait), H = wait.
    # Require 0 < H - d(W-1) < 1 and 0 < H < W/2.
    low, high = Q(n-1, n), Q(2*n, 2*n-1)
    assert (low, high) == (Q(42, 43), Q(86, 85))
    epsilon = Q(1, 1000000)
    for width in (low, low+epsilon, Q(1), high-epsilon, high):
        left = max([0] + [d*(width-1) for d in counts])
        right = min([width/2] + [1+d*(width-1) for d in counts])
        if width in (low, high):
            assert left == right
        else:
            assert left < right
            wait = (left+right)/2
            verify(rows, raw, {d: wait-d*(width-1) for d in counts},
                   (width/2-wait, wait))
    for wait in (epsilon, Q(1, 4), Q(1, 2)-epsilon):
        verify(rows, raw, dict.fromkeys(counts, wait), (Q(1, 2)-wait, wait))
        assert 43 < (n-wait)/(1-wait) < 85
    for gap in (epsilon, 1-epsilon):
        verify(rows, raw, dict.fromkeys(counts, gap))
    print("Paired clock intervals", len(counts), "two legs plus two waits", low, high)


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:]:
        raise SystemExit("Enable assertions and run without arguments.")
    check()
