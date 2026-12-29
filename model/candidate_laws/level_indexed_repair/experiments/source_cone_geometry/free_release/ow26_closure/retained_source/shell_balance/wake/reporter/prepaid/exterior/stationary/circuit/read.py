"""Check every directed relation on three observer journals against exact light cones."""

from graphlib import TopologicalSorter
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
STATIONARY = run_path(str(HERE.parent / "read.py"))
FOCUS = (16, 23, 113)


def ancestry(words, roster, focus=FOCUS):
    journals, _, _ = STATIONARY["READER"]["ordered_tickets"](words, roster)
    direct = {}
    issues = {}
    for home, journal in journals.items():
        for j, ticket in enumerate(journal, start=1):
            entry = (home, j)
            direct[entry] = {(home, j - 1)} if j > 1 else set()
            if ticket[0] == home:
                issues[ticket] = entry
    for home, journal in journals.items():
        for j, ticket in enumerate(journal, start=1):
            if ticket[1] == home:
                direct[home, j].add(issues[ticket])

    # Relay stations can establish a comparison between two enrolled stations.
    # Calculate reachability through the whole ledger before projecting it.
    ancestors = {}
    for entry in TopologicalSorter(direct).static_order():
        prior = direct[entry].copy()
        for predecessor in direct[entry]:
            prior.update(ancestors[predecessor])
        ancestors[entry] = prior
    survey = {event for event in ancestors if event[0] in focus}
    return {event: ancestors[event] & survey for event in survey}


def moving_point(event, case):
    home, rank = event
    clock = {
        16: (0, 40, 80, 120, 160, 776, 816, 1024, 1064),
        23: (112, 152, 372, 412, 452, 492),
        113: (452, 912, 952),
    }
    if case == "B3":
        clock[23] = (112, 152, 372, 412, 452, 677, 717, 757)
    if case == "Bjoint":
        clock[23] = (112, 152, 372, 412, 452, 492, 677, 717, 757, 797)
    t = clock[home][rank - 1]
    # All coordinates have been multiplied by five, so cone tests are exact.
    # 23 and 113 each move at 3/5 relative to 16 in this witness.
    x = {16: 0, 23: -56 + 3 * t, 113: -3216 + 3 * t}
    return 5 * t, x[home], 0


def static_point(event):
    home, rank = event
    clock = {
        16: (0, 2, 6, 8, 10, 26, 28, 54, 56),
        23: (7, 9, 15, 17, 19, 21),
        113: (18, 40, 42),
    }
    x, y = {16: (0, 0), 23: (5, 0), 113: (0, 12)}[home]
    return clock[home][rank - 1], x, y


def check_cones(order, points):
    comparisons = 0
    for a, (t, x, y) in points.items():
        for b, (later, xx, yy) in points.items():
            if a == b:
                continue
            assert (t, x, y) != (later, xx, yy)
            dt = later - t
            possible = dt > 0 and (xx - x) ** 2 + (yy - y) ** 2 <= dt**2
            assert possible == (a in order[b]), (a, b, possible)
            comparisons += 1
    return comparisons


def check_cuts(order):
    a0, a1, a2 = (16, 4), (16, 6), (16, 8)
    for path in (
        (a0, (23, 3), (23, 4), a1),
        (a1, (113, 2), (113, 3), a2),
    ):
        assert all(left in order[right] for left, right in zip(path, path[1:]))
    for left, right in ((a0, (113, 1)), ((113, 1), a1), (a1, (23, 7)), ((23, 7), a2)):
        assert left not in order[right]


def main():
    data = STATIONARY["read_archive"](STATIONARY["EXTERIOR"] / "books.json.gz")
    roster = data["roster"]
    comparisons = 0
    tested = 0
    for name, donor in zip(("B", "C"), data["donors"], strict=True):
        row = data["rows"][str(donor)]
        shots = [
            (name + str(n), row["trials"][str(n)][mode]["words"])
            for n in range(4)
            for mode in ("tagged", "plain")
        ]
        shots.append((name + "joint", row["joint"]))
        for case, words in shots:
            order = ancestry(words, roster)
            moving = {e: moving_point(e, case) for e in order}
            comparisons += check_cones(order, moving)
            if case in ("B0", "C0", "C3"):
                check_cones(order, {e: static_point(e) for e in order})
            if case == "B3":
                check_cuts(order)
            if case in ("B0", "C0", "C3", "Bjoint", "B3"):
                assert ((23, 6) in order[16, 8]) == (case != "B3")
            tested += 1
    assert tested == 18
    print(
        f"{tested} preparations, {comparisons} directed comparisons in the coasting chart."
    )
    print("Four missing paths checked on B3. Blank and C3 admit the resting control.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled.")
    main()
