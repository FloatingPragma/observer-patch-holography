"""A common reading across the two placements, including the wrong-door control."""

from pathlib import Path
from runpy import run_path

READER = (
    Path(__file__).parent
    / "experiments/particle_identification/joint/field_probe_x/reversible_command"
    "/continuation/lattice/same_clock/peer/two_returns/one_unit/read.py"
)


def test_anonymous_receipts():
    assert run_path(str(READER))["check"]() == (
        782536,
        16,
        256,
        1920,
        32,
        (15, 14),
        (13, 12),
    )
