"""Static witnesses for the order of the eight station marks and the incoming trains."""

from fractions import Fraction as F
from itertools import accumulate
from pathlib import Path
from runpy import run_path
import sys

T = run_path(str(Path(__file__).with_name("trains.py")))
SPINE, ZERO, N = (T[k] for k in ("SPINE", "ZERO", "N"))
EPS = F(1, 1000)


def witness(data, lengths, shifts, delay):
    """Check all mark pairs, the spine payment ordinals, and the two local instruments."""
    positions = list(accumulate(lengths, initial=F(0)))
    # At h contacts the earliest directed difference is h/2 plus the offset.
    # The preceding pair must be spacelike even after the offset.
    for j in range(1, 8):
        for i in range(j):
            h = F(j-i, 2)
            correction = abs(shifts[j]-shifts[i])
            assert h-1+correction < positions[j]-positions[i] < h-correction

    reference = {}
    for row in data:
        books = [T["appointments"](row, u) for u in SPINE]
        marks, issues, receipts = T["G"]["letters"](row, N)
        for j, v in enumerate(SPINE):
            _, all_gaps = books[j]
            gaps = all_gaps[ZERO:]
            joined = {}
            for i in (j-1, j+1):
                if not 0 <= i < len(SPINE):
                    continue
                u = SPINE[i]
                slot = books[i][0].index(v)
                depart = F(1, 2)+shifts[i]-shifts[j]+slot*EPS
                arrived = depart+abs(positions[i]-positions[j])
                assert 2*EPS < depart < arrived < 1
                joined[u] = arrived
                for k, gap in enumerate(gaps):
                    launch = k+1-u % 2
                    issue, payload = issues[u, v][ZERO+launch]
                    receipt, value = receipts[u, v][ZERO+launch]
                    assert issue == marks[u][launch]+slot
                    assert receipt == marks[v][k]+3+gap.index(u)
                    assert payload == value
            # At a relay leave room for every intake entry, in its actual order.
            floor = max(joined.values())
            assert floor < 1 and floor+delay > 1
            if v not in T["RATES"]:
                continue
            words = T["predict"](row, v)[0]
            phases = T["phase_table"](words, delay, floor)
            phases.update(joined)
            assert reference.setdefault(v, phases) == phases
            T["reports"](v, gaps, phases, delay, floor)
    return reference


def check():
    data = T["rows"]()
    # With one step allowed, five fourteenths < d < three eighths.
    regular = witness(data, [F(4, 11)]*7, [F(0)]*6+[F(-13, 100), F(0)], F(1))
    # Less reporting delay is possible if the distances can differ.
    uneven = witness(data, [F(2, 5)]*6+[F(3, 10)],
                     [F(-3*j, 100) for j in range(7)]+[F(0)], F(8, 9))
    return regular, uneven


if __name__ == "__main__":
    if not __debug__:
        sys.exit("Enable assertions.")
    print(check())
