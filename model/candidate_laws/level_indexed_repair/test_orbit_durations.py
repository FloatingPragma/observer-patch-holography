"""Check late contact ratios and reply reversals on the two-return apparatus."""
from fractions import Fraction
from pathlib import Path
from runpy import run_path


HERE = Path(__file__).parent / (
    "experiments/particle_identification/joint/field_probe_x/reversible_command/"
    "continuation/lattice/same_clock/peer/two_returns/orbit/durations"
)


def test_orbit_durations():
    result = run_path(str(HERE / "read.py"))["check"]()
    assert result == (1_240_315, 392, Fraction(77, 79), Fraction(79, 77))
