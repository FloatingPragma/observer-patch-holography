"""Cross-check local phase information, independent bills and flight constraints."""

from pathlib import Path
from runpy import run_path

HERE = (
    Path(__file__).parent
    / "experiments/particle_identification/joint/field_probe_x/reversible_command"
    "/continuation/lattice/same_clock/peer/two_returns"
)


def test_single_payee_phase_information():
    assert run_path(str(HERE / "orbit/exterior/read.py"))["check"]() == (
        {662994: (0, 5, 2, 7, 4, 1, 6, 3), 663006: (2, 5, 0, 3, 6, 1, 4, 7)},
        {1728332: (2, 7, 4, 1, 6, 3, 0, 5), 1727676: (3, 0, 5, 2, 7, 4, 1, 6)},
    )
    assert run_path(str(HERE / "orbit/prefix.py"))["check"]() == (256, 256)


def test_bills_and_enclosures():
    transfers, spans = run_path(str(HERE / "enclosure/read.py"))["check"]()
    assert transfers == 351009 and len(spans) == 28
    for p in (662994, 1728332):
        for arm, expected in (("SAFB", (48, 40)), ("SBFA", (32, 48))):
            assert tuple(spans[p, arm, branch] for branch in "XY") == expected


def test_changed_grant_order():
    rows = run_path(str(HERE / "enclosure/dates.py"))["check"]()
    assert len(rows) == 16
    assert rows[0, "pilot"][:2] == (20222, 42)
    assert rows[1, "pilot"][:2] == (19116, 43)
    for (site, arm), (_, _, fits) in rows.items():
        quiet = arm in ("free", "SA", "SB")
        assert fits == (
            arm == "free" or (quiet and site == 0),
            True,
            quiet or site == 1,
            arm != "pilot" or site == 1,
            quiet and site == 0,
            True,
        ), (site, arm, fits)
