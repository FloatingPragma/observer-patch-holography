"""Payment records and constraints on timing and a second measurement."""

from pathlib import Path
from runpy import run_path

PEER = (
    Path(__file__).parent
    / "experiments/particle_identification/joint/field_probe_x/reversible_command"
    "/continuation/lattice/same_clock/peer"
)


def test_single_terminal():
    assert run_path(str(PEER / "choice/trine/quarter/terminal/read.py"))["check"]() == (
        (1028, 1031, 1024, (5, 5, 2, 8)),
        (32674306, 32674311, 32674308, (5, 5, 2, 8)),
        (32674306, 32674311, 32674308, (5, 5, 2, 8)),
    )


def test_phase_from_bills():
    assert run_path(str(PEER / "two_returns/pause/harmonic/read.py"))["check"]() == (
        5,
        6,
        7,
        4,
    )


def test_repeated_operation_differences():
    assert run_path(str(PEER / "two_returns/enclosure/kicks/read.py"))["check"]() == (
        ((8, 7), (10, 7), (272, 271), (4, 1)),
        ((10, 8), (12, 8), (304, 302), (6, 2)),
    )
