"""Compare three isolated decay endpoints and replay the Level 202 input controls."""

from fractions import Fraction as F
from pathlib import Path
from runpy import run_path

PARTICLES = Path(__file__).resolve().parents[2]


def endpoint(parent, daughter):
    """Charged-daughter momentum when the summed missing four-momentum is null."""
    return (parent**2 - daughter**2) / (2 * parent)


def invert(ac, ab, bc):
    """Return heavy mass, middle mass and light mass squared, in momentum units."""
    if not (ac > ab > 0 and bc > 0):
        raise ValueError("Nonpositive branch momentum or reversed heavy-parent edges")
    ratio = (ac - ab) / bc
    if not 0 < ratio < 1:
        raise ValueError("The middle-to-heavy ratio must be between zero and one")
    heavy = 2 * ab / (1 - ratio**2)
    middle = ratio * heavy
    light_squared = heavy * (heavy - 2 * ac)
    if not 0 < light_squared < middle**2:
        raise ValueError("No strictly ordered positive triad")
    return heavy, middle, light_squared


def check_kinematics():
    a, b, c = map(F, (12, 6, 2))
    x, y, z = endpoint(a, c), endpoint(a, b), endpoint(b, c)
    assert (x, y, z) == (F(35, 6), F(9, 2), F(8, 3))
    for gain in (F(1), F(7, 11), F(3)):
        assert invert(gain * x, gain * y, gain * z) == (
            gain * a,
            gain * b,
            (gain * c) ** 2,
        )

    # Independently detected C from the cascade, forward in both rest frames.
    energy_b = a - y
    energy_c_in_b = b - z
    boosted_c = (energy_b * z + y * energy_c_in_b) / b
    assert boosted_c == x

    # The physical masses can stay fixed while one branch has a massive
    # residual at its edge. The zero-threshold inverse still gives a legal,
    # different triad. This control cannot be rejected by fit quality alone.
    shifted_y, energy_b = F(99, 28), F(195, 28)
    assert energy_b**2 - shifted_y**2 == b**2
    assert (a - energy_b) ** 2 - shifted_y**2 == F(90, 7)
    other_a, other_b, other_c_squared = invert(x, shifted_y, z)
    assert other_b / other_a == F(193, 224)
    assert other_c_squared / other_a**2 != c**2 / a**2


def check_native_inputs():
    # The source reader matches payers to recipients in the original books
    # and verifies the local order, per-input ablations and work standards.
    read = run_path(str(PARTICLES / "outlets/three_captures/read.py"))
    mountings = read["score"]()
    for row in mountings.values():
        parent, first, second = row["traps"]
        assert row["subsets"]["1"] == [parent]
        assert row["subsets"]["6"] == [first, second]
        assert row["subsets"]["7"] == [parent, first, second]
        assert row["unorderedJointCapturePairs"] == 3
    return len(mountings)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check_kinematics()
    print(f"Parent-only: one catch at all {check_native_inputs()} mountings.")
    pdg = run_path(str(PARTICLES / "energy/rest_pair/spectrum.py"))["PDG"]
    c, b, a = (F(central) for central, _ in pdg)
    x, y, z = endpoint(a, c), endpoint(a, b), endpoint(b, c)
    assert invert(x, y, z) == (a, b, c**2)
    margin = x - y - z**2 / x
    assert c**2 / a**2 == (x - y) * x * margin / (y * z**2)
    assert F("73.21") < margin * 1_000_000 < F("73.22")
    print("Terrestrial mass inputs, ideal null thresholds, MeV/c:")
    print(
        f"tau to e: {float(x):.6f}, tau to mu: {float(y):.6f}, mu to e: {float(z):.6f}"
    )
    print(f"tau edge difference: {float(x - y):.6f}")
