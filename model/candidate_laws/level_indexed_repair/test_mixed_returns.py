"""Independent controls for paired phase, travel and work."""

from pathlib import Path
from runpy import run_path

MIXER = (
    Path(__file__).parent
    / "experiments/particle_identification/joint/field_probe_x/reversible_command"
    "/continuation/lattice/same_clock/peer/two_returns/mixer"
)


def test_preparation_and_missing_payments():
    assert run_path(str(MIXER / "read.py"))["check"]() == (
        (345892, 114, 231282, 83, (39, 56)),
        (327279, 138, 218958, 72, (37, 57)),
    )


def test_independent_prices_and_returns():
    assert run_path(str(MIXER / "later.py"))["check"]() == (
        (122446, (44, 54, 82, 35)),
        (115845, (35, 35, 40, 50)),
    )


def test_route_and_reversed_grant_order():
    assert run_path(str(MIXER / "echo/read.py"))["check"]() == (179808, 64, 64)
