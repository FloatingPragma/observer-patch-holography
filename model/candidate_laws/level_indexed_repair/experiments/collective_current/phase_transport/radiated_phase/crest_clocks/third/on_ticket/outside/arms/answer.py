"""A local epoch that survives changes in receiver priority."""

from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
LOCK = run_path(str(HERE / "lock.py"))
PANEL = LOCK["PANEL"]


def ticks(events, pilot):
    """Mark the first issue following each pilot receipt, whatever its target."""
    pending = False
    for i, (sent, partner) in enumerate(events):
        if not sent and partner == pilot:
            if pending:
                raise ValueError("Two pilot receipts before the next issue")
            pending = True
        elif sent and pending:
            yield i
            pending = False
    if pending:
        raise ValueError("Pilot receipt without a following issue")


def compare(books, plan):
    x, y, z, p, q, _ = plan
    clocks = {x: p, y: q}
    local = {h: books[h] for h in (x, y, z)}
    order = LOCK["predecessors"](local, clocks, ticks)
    positions = {}
    for h, pilot in clocks.items():
        events = list(PANEL["events"](local[h]))
        # Count issues at each pilot receipt, independently of the marked dates.
        issued = 0
        expected = []
        for sent, partner in events:
            if sent:
                issued += 1
            elif partner == pilot:
                expected.append(issued + 1)
        ordinal = {i: k for k, i in enumerate((i for i, (s, _) in enumerate(events) if s), 1)}
        positions[h] = [ordinal[i] for i in ticks(events, pilot)]
        assert expected and positions[h] == expected
        assert len(order[h]) == len(expected) + 1
    return positions, order


def first_miss(order):
    return min((j for row in order.values() for j, t in enumerate(row) if j - t > 1),
               default=None)


def check():
    four = LOCK["records"]()[:4]
    for b, plan, first in zip(four, LOCK["PLAN"][:4], (11, 120, 106, 237), strict=True):
        _, order = compare(b, plan)
        assert first_miss(order) == first
        for row in order.values():
            assert row[:plan[-1]+1] == [0] + list(range(plan[-1]))

    cases = list(PANEL["archive"]())
    assert len(cases) == 24
    for j in range(0, len(cases), 2):
        plan = LOCK["PLAN"][j // 6]
        direct = compare(cases[j], plan)
        reverse = compare(cases[j+1], plan)
        assert direct == reverse
        _, order = direct
        if j == 22:
            assert first_miss(order) == 563
            assert order[10][563] == 561
            assert (len(order[0])-1, len(order[10])-1) == (1060, 1072)
            for row in order.values():
                assert row[:486] == [0] + list(range(485))
        print("Opening pair", j // 2, "first possible lead over one", first_miss(order))


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
