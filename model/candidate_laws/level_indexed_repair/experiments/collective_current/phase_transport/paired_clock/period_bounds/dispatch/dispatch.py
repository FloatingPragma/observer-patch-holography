"""How informative is one local dispatch report? Exact replay, Python 3.11+."""

from collections import Counter
from fractions import Fraction
from pathlib import Path
from runpy import run_path

BASE = run_path(str(Path(__file__).resolve().parents[1] / "check.py"))
A, B, C, U, V = (BASE[k] for k in "ABCUV")
P = BASE["P"]

# Each word lists consecutive comparisons with the given multiplicity.
# The two midpoint inequalities are added separately in certificate().
LOW = (
    (19, 1, "B9 A9"), (19, 1, "A27 B28"),
    (22, 1, "B12 A12"), (22, 1, "A18 B19"),
    (25, 1, "B6 A6"), (25, 1, "A27 B29"),
    (28, 1, "B1 B2 B3"), (28, 1, "B5 B6"),
    (28, 1, "B7 B8 B9"), (28, 1, "B10 B11 B12"),
    (28, 2, "U1 U2 V1 V2 A3"),
    (28, 1, "A21 B22"), (28, 1, "A24 B25"),
)

HIGH = (
    (19, 2, "U1 U2 B3"), (19, 2, "V1 V2 U1"),
    (19, 1, "A3 V3 V4 V5"), (19, 1, "V29 A30"),
    (19, 2, "A12 V13"), (19, 4, "B21 A21"), (19, 2, "A3 B4"),
    (22, 2, "V1 U1 U2 B3"),
    (22, 1, "A3 V4 V5"), (22, 1, "V29 A30"),
    (22, 2, "A12 V13"), (22, 4, "B24 A24"), (22, 2, "A3 B5"),
    (25, 2, "B18 A18"), (25, 2, "A3 B4"),
    (28, 2, "B5 B6"), (28, 4, "B8 B9"), (28, 4, "B10 B11 B12"),
    (28, 8, "U1 U2"), (28, 8, "V1 V2"),
    (28, 8, "U26 V25"), (28, 8, "V26 A27"),
    (28, 4, "A6 B8"), (28, 4, "A9 B10"),
)


def certificate(panels, terms, receipt, multiplier, expected):
    """Check every positive difference, including the hypothetical midpoint."""
    phases, resets, periods = Counter(), Counter(), Counter()

    def add(q, x, i, weight):
        cycle, phase = divmod(i - 1, P)
        station = (0 if x in (A, B) else q, x)
        phases[station, phase] += weight
        resets[q, x] += weight
        periods[station] += weight * cycle

    for q, weight, path in terms:
        assert weight > 0
        events = [(BASE[s[0]], int(s[1:])) for s in path.split()]
        for (x, i), (y, j) in zip(events, events[1:]):
            assert (x, i, y, j) in panels[q]
            add(q, x, i, -weight)
            add(q, y, j, weight)
    # U receives after the midpoint of this B gap, by the new report.
    assert multiplier > 0 and receipt in (3, 27)
    add(28, U, receipt - 2, 2 * multiplier)
    add(28, B, receipt, -multiplier)
    add(28, B, receipt + 1, -multiplier)
    assert not any(phases.values()) and not any(resets.values())
    assert {u: v for u, v in periods.items() if v} == expected


def witness(edges, pa, pb, changed, late):
    """Integer dates with weak endpoint inequalities or one strict interior."""
    margin = int(pa == pb)
    periods = dict.fromkeys({x for x, _, _, _ in edges}, (pa + pb) // 2)
    assert len(periods) == 3 + 4 * 82
    periods[0, A], periods[0, B] = pa, pb
    periods.update(changed)
    dates = {(x, r): 0 for x in periods for r in range(P)}

    def date(x, i):
        k, r = divmod(i - 1, P)
        return dates[x, r] + k * periods[x]

    def require(x, i, lower):
        if lower <= date(x, i):
            return False
        k, r = divmod(i - 1, P)
        dates[x, r] = lower - k * periods[x]
        return True

    def twice_midpoint(i):
        return date((0, B), i) + date((0, B), i + 1)

    for _ in range(200):
        updated = False
        for x, i, y, j in edges:
            updated |= require(y, j, date(x, i) + margin)
        for i in late:
            updated |= require((28, U), i - 2, (twice_midpoint(i) + 1) // 2 + margin)
        if not updated:
            break
    else:
        raise AssertionError("Witness search did not converge")
    assert all(date(y, j) >= date(x, i) + margin for x, i, y, j in edges)
    assert all(2 * date((28, U), i - 2) >= twice_midpoint(i) + margin for i in late)
    return Fraction(pb, pa)


def check():
    assert BASE["check"]()["joint"] == (Fraction(5, 6), Fraction(11, 9))
    panels = {}
    for (level, rot, desc, j, q), books, marks in BASE["PATTERN"]["LAB"]["records"](True):
        if level != 202 or q not in BASE["MASKS"]:
            continue
        assert (rot, desc, j, len(books)) == (1, True, 4, 85)
        panels[q] = BASE["comparisons"](books, marks)
        if q != 28:
            continue
        lab = BASE["PATTERN"]["LAB"]["LAB"]
        for shift, ordinal in ((0, 1), (24, 9)):
            for x, i, op, door, y, n in (
                (B, 3, 6, 2, U, 1), (U, 2, 4, 0, V, 1), (V, 2, 3, 1, A, 3)
            ):
                i, op, n = i + shift, op + 2 * shift, n + shift
                assert lab["step"](x, door) == y and lab["step"](y, door) == x
                assert books[x][op - 1] == door
                assert books[x][:op].count(door) == ordinal
                assert sum(a >= 3 for a in books[x][:op]) == i
                inbound = [a for a in books[y] if a >= 3]
                assert inbound[n - 1] == door + 3 and inbound[:n].count(door + 3) == ordinal
                assert (x, i, y, n) in panels[q]
                if x == B:
                    assert books[x][op] >= 3  # Last issue before the next receipt.

    certificate(panels, LOW, 3, 1, {(0, A): -7, (0, B): 8})
    certificate(panels, HIGH, 27, 4, {(0, A): 30, (0, B): -26})

    # Feasible dates in the stricter subclass with A, B and C fixed into all runs.
    def site(q, x):
        return (0 if x in (A, B, C) else q, x)

    joint = {(site(q, x), i, site(q, y), j) for q, edges in panels.items()
             for x, i, y, j in edges}
    both = (3, 27)
    low = witness(joint, 24, 20, {(19, U): 21, (19, V): 21}, (27,))
    late_3 = witness(joint, 16, 14, {}, both)
    mid = witness(joint, 12000, 12000, {}, both)
    late_27 = witness(joint, 26, 30, {(19, U): 29, (25, U): 30, (28, V): 26}, both)
    high = witness(joint, 18, 22, {(19, U): 21, (25, U): 22, (25, V): 19,
                                  (28, V): 19}, (3,))
    assert low < late_3 < mid < late_27 < high
    return {"books": (low, high), "operation 6 late": (late_3, high),
            "operation 54 late": (low, late_27), "both late": (late_3, late_27)}


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    for report, (lo, hi) in check().items():
        print(report, lo, "< P_B/P_A <", hi)
