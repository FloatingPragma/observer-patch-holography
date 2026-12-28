"""Check the angle-only recoil calculation and design a three-mass comparison."""

from fractions import Fraction
import json
from math import atan, degrees, isclose, sqrt
from pathlib import Path


def angular_readout(cosine, sine, forward, transverse):
    """Use relative directions; the magnitude of the target momentum cancels."""
    assert sine > 0 and cosine < 1 and transverse > 0
    return (forward / transverse) * sine / (1 - cosine) - 1


def example(incident, mass, cosine, sine, guide_kick=0):
    """An ideal two-body event. A transverse guide impulse is a control."""
    assert cosine**2 + sine**2 == 1
    outgoing = incident * mass / (mass + incident * (1 - cosine))
    forward = incident - outgoing * cosine
    transverse = outgoing * sine
    target_energy = mass + incident - outgoing
    assert target_energy**2 == mass**2 + forward**2 + transverse**2
    return angular_readout(cosine, sine, forward, transverse + guide_kick)


def recoil_angle(incident, mass):
    """Target bearing in degrees when the outgoing ray is at a right angle."""
    return degrees(atan(mass / (mass + incident)))


def largest_minimum_gap(a, b, c):
    """Equalize the two adjacent angle gaps for the three reference masses."""
    quadratic = 2 * b - a - c
    linear = (b - a) * (b + c) - (c - b) * (a + b)
    constant = 2 * b * ((b - a) * c - (c - b) * a)
    energy = (-linear - sqrt(linear**2 - 4 * quadratic * constant)) / (2 * quadratic)
    # The lighter pair's gap is already decreasing and the heavier pair's
    # gap still increasing here. On opposite sides one of them is smaller.
    assert sqrt(2 * a * b) < energy < sqrt(2 * b * c)
    return energy


def check():
    energies = (Fraction(2), Fraction(5))
    a, b = Fraction(3), Fraction(7)
    readings = []
    for energy in energies:
        first = example(energy, a, Fraction(-3, 5), Fraction(4, 5))
        second = example(energy, b, Fraction(5, 13), Fraction(12, 13))
        assert first == energy / a and second == energy / b
        readings.append((first, second))
    (x, y), (u, held) = readings
    assert x * held == y * u and x / y == b / a
    assert y * u / x == Fraction(5, 7)
    changed = example(energies[1], b, Fraction(5, 13), Fraction(12, 13),
                      guide_kick=Fraction(1, 5))
    assert x * changed != y * u
    # A common change of energy units preserves every measured angle.
    assert example(11 * energies[0], 11 * a, Fraction(-3, 5), Fraction(4, 5)) == x
    print(f"Exact held angular readout {held}; transverse-impulse control {changed}.")

    repo = Path(__file__).resolve().parents[6]
    receipt = repo / "code/particles/runs/leptons/koide_balance_comparison.json"
    inputs = json.loads(receipt.read_bytes())["measured_imports"]["values_mev"]
    masses = [float(inputs[name][0]) for name in ("electron", "muon", "tau")]
    energy = largest_minimum_gap(*masses)
    angles = [recoil_angle(energy, mass) for mass in masses]
    assert isclose(angles[1] - angles[0], angles[2] - angles[1], abs_tol=1e-10)
    print(f"Laboratory comparison at {energy:.6f} MeV: "
          + ", ".join(f"{angle:.6f} degrees" for angle in angles))
    print(f"Smallest adjacent separation {min(b - a for a, b in zip(angles, angles[1:])):.6f} degrees.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
