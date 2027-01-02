"""Check the two end cuts at 19, the drive comparison and release signs."""

from fractions import Fraction as Q
from itertools import product
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
BOOKS = run_path(str(HERE.parent / "phase_marks/catch_up.py"))


def answer(w):
    """The same ternary question about the local book at every cut."""
    plus = minus = 0
    for v in w:
        plus += v == 3
        minus += v == -3
        if plus == 19:
            return "receipt"
        if minus == 9:
            return "issue"
    return "neither"


def marks(w):
    return [i for i, v in enumerate(w, 1) if v > 0]


def bracket():
    cut, through, _, _ = BOOKS["records"]()
    assert (cut[10], cut[8], cut[19]) == (114, 32, 12)
    for units, end, result in ((36, 55, "issue"), (37, 54, "receipt")):
        w = through[units]
        assert len(w[19]) == 20 and len(w[8]) == 56
        assert marks(w[19])[7:10] == [15, 17, 19]
        assert (marks(w[8])[22], marks(w[8])[27]) == (45, end)
        assert w[8][44:46] == (19, -21)
        assert w[8][end - 1] == 3 and w[8][end] < 0
        assert (w[8][:45].count(3), w[8][:45].count(-3)) == (16, 7)
        assert (w[8][:end].count(3), w[8][:end].count(-3)) == (19, 9 - (units == 37))
        assert answer(w[8][:45]) == "neither" and answer(w[8][:end]) == result
        assert w[8][55] == -19
        edges = set(BOOKS["predecessors"](w))

        def path(*blocks):
            events = [(u, i) for u, a, b in blocks for i in range(a, b + 1)]
            assert all(pair in edges for pair in zip(events, events[1:]))

        path((10, 114, 115), (3, 71, 76), (8, 36, 38), (19, 13, 15))
        path((19, 15, 16), (8, 45, 56), (19, 19, 20))
        # All order-respecting prefix lengths at the two end cuts.
        assert {answer(w[8][:n]) for n in range(45)} == {"neither"}
        assert answer(w[8]) == result
        print(units, "units, receipts 8 to 10 at 19, 23 to 28 at 8:", result)
    a, b = through[36][8], through[37][8]
    assert a != b
    for sign in (-1, 1):
        assert [v for v in a if v * sign > 0] == [v for v in b if v * sign > 0]


def work():
    # Three changes of energy basis. These give ground-relative means on
    # one evolving copy and independent copies of the initial input.
    # Alternating a diagonal and a transverse qubit Hamiltonian, every
    # full segment gives a half turn of the Bloch vector.
    # H_j = rate * (I - axis.sigma)/2, times measured in units pi hbar.
    for rates in ((1, 2, 3, 4), (4, 1, 3, 2), (1, 1, 1, 1)):
        durations = [Q(1, r) for r in rates]
        initial = (1, 0)
        actual = initial
        differences = []
        switched = 0
        for j, r in enumerate(rates):
            axis = (j + 1) % 2

            def mean(prep, k):
                return Q(rates[k] * (1 - prep[(k + 1) % 2]), 2)

            delta = mean(initial, j) - mean(actual, j)
            if j:
                before = mean(initial, j - 1) - mean(actual, j - 1)
                assert before == differences[-1]
                switched += (delta - before) * sum(durations[j:])
            differences.append(delta)
            actual = tuple(s if i == axis else -s for i, s in enumerate(actual))
        assert switched == sum(
            x * y for x, y in zip(durations, differences, strict=True)
        )
    # The rotating control, angular frequency one. Actual power vanishes
    # despite a distinct endpoint. The reference excess is unbounded.
    for e in (Q(1), Q(1, 2), Q(1, 32), Q(1, 1000)):
        high = 1 / e
        assert high * e - 1 == 0
        assert (high + e) / 2 - e == (high - e) / 2
    # Check the phase and column identities of the near-optimal drive.
    for c, d, s in product(
        (Q(1, 3), Q(1), Q(3)), (Q(1, 8), Q(1, 1024)), (Q(0), Q(3, 5), Q(1))
    ):
        phase = c / (s + d)
        common = c * (s + d) - phase * s**2
        assert 0 < common <= 2 * c * d
        assert common + s**2 * phase == c * (s + d)
        first = (s**2 + common**2 * (1 - s**2)) / (c * (s + d))
        assert (s - d) / c <= first <= s / c + 4 * c * d
    # w=3/2 and b=0 permit alpha=1/2.
    assert Q(1, 2) * (Q(1, 2) + Q(3, 2)) == 1


def geometry():
    # Dimensionless data R=G=1. No fit to the actual releases.
    for mass, F, pressure in product(
        (Q(0), Q(1, 10), Q(3, 10)), (Q(1, 3), Q(1), Q(2)), (Q(-1, 10), Q(0), Q(1, 5))
    ):
        # pressure denotes 4 pi G p_r, lambda denotes Lambda/3.
        lam = 1 - 2 * mass - F**2
        g = (mass + pressure - lam) / F
        assert g + (1 - F**2 - pressure) / F == 3 * mass / F
    F = Q(4, 5)
    lam = mass = (1 - F**2) / 3
    assert (mass - lam) / F == 0 and (1 - F**2) / F == 3 * mass / F > 0
    # With no mass, nonzero lambda can produce acceleration by itself.
    lam = 1 - F**2
    assert -lam / F < 0 and -lam / F + (1 - F**2) / F == 0


def check():
    bracket()
    work()
    geometry()


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
