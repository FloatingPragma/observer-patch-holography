"""Exact controls for the determinant clock and the held-out phase test."""

from itertools import product
from pathlib import Path
from runpy import run_path

ROOTS = (1, 1j, -1, -1j)
# All complex numbers below are small Gaussian dyadics. Binary64 is
# exact here (at most four factors with <= 8 fractional bits apiece).


def port(fringe):
    """Sum over all phase choices and both binary outcomes."""
    total = 0
    for w, d in product(ROOTS, (1, -1)):
        prob = (1 + d * (w * fringe).real) / 8
        assert 0 <= prob <= 1 / 4
        total += prob * 2 * w.conjugate() * d
    assert total == fringe
    return total


def det(m):
    a, b, c, d = m
    return a * d - b * c


def read(m, overlap):
    a, b, c, d = m
    ref = port(overlap)
    xp, xm, yp, ym, zp, zm = (
        port(overlap * f)
        for f in (
            (a + d + b + c) / 2,
            (a + d - b - c) / 2,
            (a + d + 1j * (b - c)) / 2,
            (a + d - 1j * (b - c)) / 2,
            a,
            d,
        )
    )
    # Conditional independence permits factoring the four binary sums.
    num = (xp * xm + yp * ym - (zp * zp + zm * zm) / 2) * (ref * ref).conjugate()
    den = (ref * ref) * (ref * ref).conjugate()
    assert num == det(m) * den
    return num, den


def mul(m, n):
    a, b, c, d = m
    x, y, z, w = n
    return a * x + b * z, a * y + b * w, c * x + d * z, c * y + d * w


def singlet(m):
    # Antisymmetric coefficient matrix maps as M J M^T.
    a, b, c, d = m
    mm = mul(m, mul((0, 1, -1, 0), (a, c, b, d)))
    assert mm == (0, det(m), -det(m), 0)
    z = det(m)
    assert (1 + z) * (1 + z).conjugate() / 4 == (1 + z.real) / 2


def probes():
    # Every combination of real and imaginary entries on a small grid.
    # Bound the operator norm by the Frobenius norm before reading ports.
    for m in product([0, 1 / 4, -1 / 4, 1j / 4, -1j / 4], repeat=4):
        read(m, 1j)
    x = (0, 1j, 1j, 0)
    z = (1j, 0, 0, -1j)
    turn = ((1 + 1j) / 2, (1 + 1j) / 2, (-1 + 1j) / 2, (1 - 1j) / 2)
    assert mul(x, turn) != mul(turn, x) and mul(z, turn) != mul(turn, z)
    for m in (mul(x, turn), mul(turn, z), mul(turn, x), mul(z, turn)):
        assert det(m) == 1
        for phase in ROOTS:
            arm = mul((1, 0, 0, phase), m)
            singlet(arm)
            for w in ROOTS:
                assert read(arm, w / 2) == (phase / 16, 1 / 16)
    # The ordinary mean vanishes. Fourth moments still recover the phase.
    samples = [
        (w * a, mul((1, 0, 0, 1j), m))
        for w, a, m in product(ROOTS, (1, 1 / 2), (x, turn))
    ]
    assert sum(c for c, _ in samples) == sum(c * m[0] for c, m in samples) == 0
    n, d = map(sum, zip(*(read(m, c) for c, m in samples), strict=True))
    assert d.real > 0 and d.imag == 0 and n == 1j * d
    weak = read(x, 1 / 2)
    strong = read(mul((1, 0, 0, -1), turn), 1)
    assert 17 * (weak[0] + strong[0]) == -15 * (weak[1] + strong[1])
    # Independent signs on probes erase the numerator at fixed determinant.
    assert sum(a * b for a, b in product((1, -1), repeat=2)) == 0
    # Quarter-turn scalar from unequal holds or equal holds with detuning.
    for ticks in range(4):
        # Common unperturbed rate 1 quarter-turn/tick. Use either
        # 1+ticks versus 1, or one tick at rates 1+ticks versus 1.
        def phase(rate, time):
            return ROOTS[(rate * time) % 4]

        delayed = phase(1, 1 + ticks) * phase(1, 1).conjugate()
        biased = phase(1 + ticks, 1) * phase(1, 1).conjugate()
        long = (delayed, 0, 0, delayed)
        shifted = (biased, 0, 0, biased)
        assert long == shifted and det(shifted) == ROOTS[2 * ticks % 4]


def joint(settings, scalar):
    # Average the joint plus probability. Chi+pi gives the minus port.
    total = 0
    for c, sign in product(ROOTS, (1, -1)):
        prob = 1
        for p, w in settings:
            prob *= (1 + (w * c * (1 - p + p * sign * scalar)).real) / 2
        total += prob
    return total / 8


def obstruction():
    inputs = list(product((0, 1 / 2, 1), ROOTS))
    for trial in product(inputs, repeat=3):
        assert joint(trial, 1) == joint(trial, 1j)
    trial = ((0, 1), (0, 1), (1, 1), (1, 1))
    assert joint(trial, 1) == 5 / 32 and joint(trial, 1j) == 1 / 8
    print("All 1728 triples agree. Four plus ports give 5/32 or 1/8.")


def check():
    run_path(str(Path(__file__).with_name("fringe.py")))["check"]()
    probes()
    obstruction()


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Use assertions.")
    check()
