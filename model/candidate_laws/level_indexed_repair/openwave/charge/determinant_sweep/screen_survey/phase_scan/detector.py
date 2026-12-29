"""Synthetic determinant fringes for asymmetric two-lane propagation on paid loops."""

import cmath
from fractions import Fraction as F
from itertools import pairwise
import math
from pathlib import Path
from runpy import run_path

ROOT = Path(__file__).resolve().parent
base = run_path(str(ROOT / "check.py"))


def phase(turns):
    return cmath.exp(1j * math.tau * float(turns))


def recover(odd, signals, alpha, error):
    # The same odd-loop square is a scalar on both input lanes. Direct
    # reference-arm comparisons measure Re(conjugate(alpha) * signal).
    reference_real = base["normalize"](alpha.real + error)
    assert abs(alpha.real) <= 0.6 and abs(reference_real) <= 0.6
    sine = math.sqrt(1 - reference_real**2)
    readings = []
    for j, (swapped, pair) in enumerate(zip(odd, signals, strict=True)):
        decoded = []
        # Identical nominal readings for the repeated start and endpoint.
        n = j if j < len(signals) - 1 else 0
        for lane, p in enumerate(pair):
            noise = error if (n + lane) % 2 else -error
            c = base["normalize"](p.real + noise)
            d = base["normalize"]((alpha.conjugate() * p).real - noise)
            decoded.append(complex(c, (d - reference_real * c) / sine))
            assert (
                abs((alpha.conjugate() ** 2 * p).real - (2 * reference_real * d - c))
                < 4.2 * error + 1e-12
            )
        readings.append(-decoded[0] if swapped else decoded[0] * decoded[1])
    assert abs(readings[-1] - readings[0]) < 1e-12
    winding = sum(cmath.phase(q / p) for p, q in pairwise(readings)) / math.tau
    assert abs(winding - round(winding)) < 1e-10
    return abs(round(winding))


def check():
    for level in (1, 2):
        scalar, split = base["curves"](level)
        for case in range(3):
            if case == 2:
                data = split
            else:
                data = [(odd, (samples[case],) * 2) for odd, samples in scalar]
            lanes = [odd for odd, _ in data]
            assert sum(a != b for a, b in pairwise(lanes)) == 12
            direct = []
            true_angles = []
            for swapped, (s, t) in data:
                a, b = phase(s), phase(t)
                direct.append((a * b, a * b) if swapped else (a, b))
                true_angles.append((s + t + F(swapped, 2)) % 1)
            anchor = next(
                i
                for i, (o, (p, _)) in enumerate(zip(lanes, direct, strict=True))
                if o and abs(p.real) <= 0.55
            )
            alpha = direct[anchor][0]
            assert direct[anchor][1] == alpha
            advances = [base["principal"](b - a) for a, b in pairwise(true_angles)]
            assert max(map(abs, advances)) <= F(3, 16)
            assert sum(advances) == (-2, -1, -1)[case]
            for error in (0, 0.02):
                assert recover(lanes, direct, alpha, error) == abs(sum(advances))
        print(level, "common odd reference, determinant winding magnitudes 2 / 1 / 1")
    # Separate handedness at the two laboratories spoils the product.
    w = phase(F(1, 3))
    assert w.real == w.conjugate().real and abs(w * w - w * w.conjugate()) > 1
    # A singular shared reference is blind to individual conjugation.
    assert (1 * w).real == (1 * w.conjugate()).real


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
