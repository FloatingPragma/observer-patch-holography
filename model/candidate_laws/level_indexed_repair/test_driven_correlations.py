"""Observer-only decoding, conditional controls and measured lag-two products."""

from fractions import Fraction
from pathlib import Path
from runpy import run_path

LAB = (
    Path(__file__).parent
    / "experiments/particle_identification/joint/field_probe_x/reversible_command/continuation/lattice"
)


def test_single_inquiries():
    module = run_path(str(LAB / "check.py"))
    first, later, ticks = module["local_reader"]()
    assert len(first) == len(later) == 54
    assert ticks == {3: 135, 4: 60, 5: 15, 6: 6}
    module["verify_transfers"](later)
    assert len(module["real_modes"]()) == 14


def test_positive_pair_and_clock_calibration():
    module = run_path(str(LAB / "modes.py"))
    assert len(module["verify_modes"]()) == 18
    assert module["census"]() == (864, 216)
    assert module["adjusted"]() == 144


def test_later_products():
    held = run_path(str(LAB / "same_clock/held.py"))
    assert held["correlations"]() == (
        (1, Fraction(7, 16), Fraction(49, 256)),
        (1, Fraction(1, 16), Fraction(1, 256)),
    )


def test_rotated_control():
    rotated = run_path(str(LAB / "same_clock/rotation.py"))
    results = rotated["check"]()
    assert set(results) == {"5/1", "6/-1"}
    for n, failures, opening, residues in results.values():
        assert (n, failures) == (532, 196)
        assert tuple(map(sum, opening)) == (41, 40, 40, 41)
        assert residues == {0: 336, 1: 98, 2: 98}


def test_free_count_control():
    check = run_path(
        str(
            Path(__file__).parent
            / "experiments/collective_current/phase_transport/paired_clock/three_axes/outward.py"
        )
    )
    assert len(check["check"]()) == 4


def test_consecutive_receipts():
    trial = run_path(str(LAB / "same_clock/batch.py"))
    expected = {
        (
            "records",
            1,
        ): "0d0f7da49f9c34ff3d15aa2ae279ed6c111904b8b7c50385fc6beab374265002",
        (
            "later",
            1,
        ): "3060f343cb935a9f6c2945dd160691444238cbfdcfb34a3e1f8a95baea47d97c",
        (
            "later",
            12,
        ): "77c611888d9956fdc98f9fa39dc6b9c6f2c057b72a3a078e4ce2723ec2998f02",
    }
    outputs = trial["check"]()
    assert len(outputs) == 6
    for (series, count), digest in expected.items():
        for mount in ("5/1", "6/-1"):
            assert outputs[series, mount, count][-1] == digest
    threshold = trial["RETURNS"]["threshold"]
    assert threshold() == Fraction(9715, 17394)
    assert threshold(Fraction(1, 8)) == Fraction(262925, 278283)
