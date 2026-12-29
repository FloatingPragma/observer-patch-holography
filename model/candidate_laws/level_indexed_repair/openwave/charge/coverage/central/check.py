"""Re-read the paid standards and verify the proposed ideal fringe readings."""

from fractions import Fraction as F
import gzip
import json
from itertools import product
from pathlib import Path
import runpy

HERE = Path(__file__).resolve().parent
COVERAGE = HERE.parent
REAL = (F(1), F(1, 2), F(-1, 2), F(-1), F(-1, 2), F(1, 2))
# The imaginary part is stored in units of sqrt(3)/2.
IMAG = (0, 1, 1, 0, -1, -1)


def native_meters():
    reader = runpy.run_path(str(COVERAGE / "read.py"))
    start, near, priority = reader["MODEL"]["survey"]()
    schedules = json.loads((COVERAGE / "readings.json").read_text())["challenges"]
    with gzip.open(COVERAGE / "books.json.gz", "rt") as stream:
        books = json.load(stream)
    readings = {}
    for label in ("cycle0", "cycle1", "twoStandards1", "mixedCycle"):
        schedule, _ = schedules[label]
        hands = list(start)
        payments = reader["check_window"](
            books[label + "/0"]["prepTickets"], schedule, near, priority, hands
        )
        assert list(start) == hands
        counts = []
        for home in range(32, 38):
            assert near[home][1] == 40
            counts.append(payments[home].count(1))
        a, b = sum(counts[::2]), sum(counts[1::2])
        readings[label] = ((a, b), (F(a + b, 162), F(5 * a - 4 * b, 108)))
    assert readings == {
        "cycle0": ((84, 78), (1, 1)),
        "cycle1": ((78, 84), (1, F(1, 2))),
        "twoStandards1": ((156, 168), (2, 1)),
        "mixedCycle": ((240, 246), (3, 2)),
    }
    return readings


def fringe(residues, power):
    exponents = [(power * r) % 6 for r in residues]
    count = len(exponents)
    real = sum(REAL[k] for k in exponents) / count
    imag = F(sum(IMAG[k] for k in exponents), count)
    return real, imag


def bright(residues, power):
    return (1 + fringe(residues, power)[0]) / 2


def main():
    meters = native_meters()
    for label in ("cycle0", "cycle1", "twoStandards1", "mixedCycle"):
        outlets, proposed_charges = meters[label]
        six_q = [6 * F(q) for q in proposed_charges]
        assert all(x.denominator == 1 for x in six_q)
        predicted = [bright([int(x)], 3) for x in six_q]
        print(
            f"{label} native outlets {outlets}, conditional triple-turn "
            f"bright fractions {' and '.join(map(str, predicted))}"
        )
        assert predicted == ([1, 0] if label == "cycle1" else [1, 1])

    for y, triality, parity in product(range(6), range(3), range(2)):
        residue = (y + 2 * triality + 3 * parity) % 6
        cube_null = (3 * residue) % 6 == 0
        square_null = (2 * residue) % 6 == 0
        assert cube_null == ((y + parity) % 2 == 0)
        assert square_null == ((y + 2 * triality) % 3 == 0)
        assert (cube_null and square_null) == (residue == 0)

    # Linear identities on pure residues extend to all mixtures.
    for r in range(6):
        c1, c2, c3 = (fringe([r], power)[0] for power in (1, 2, 3))
        assert (1 + 2 * c1 + 2 * c2 + c3) / 6 == (r == 0)
        assert (1 - 2 * c1 + 2 * c2 - c3) / 6 == (r == 3)
        assert (1 - c3) / 2 == (r % 2 != 0)
        assert 2 * (1 - c2) / 3 == (r % 3 != 0)

    a, b = [0, 1], [3, 4]
    for k in (2, 3):
        assert fringe(a, k) == fringe(b, k)
    assert (bright(a, 2), bright(a, 3)) == (F(5, 8), F(1, 2))
    assert (bright(a, 1), bright(b, 1)) == (F(7, 8), F(1, 8))
    # Same Q=1/3 at t=0 and t=2, with y=2 and n=d=0.
    assert [bright([2 * t + 2], 2) for t in (0, 2)] == [F(1, 4), 1]
    print("All 36 weights, six phase residues and both mixed preparations passed.")


if __name__ == "__main__":
    main()
