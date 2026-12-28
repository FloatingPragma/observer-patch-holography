"""Independent regressions for the two-exit, remote-clock and mass comparisons."""

from fractions import Fraction
from pathlib import Path
import runpy

import pytest

PRONGS = Path(__file__).parent / "experiments/particle_identification/joint/prong_bearings"
HERE = PRONGS / "catchers/incidence"


def test_inlet_response_and_flight_inference():
    runpy.run_path(str(HERE / "read.py"))["main"]()


def test_remote_dates_and_intervals():
    runpy.run_path(str(HERE / "read_clocks.py"))["main"]()


def test_credit_is_checked_against_the_local_history():
    reader = runpy.run_path(str(HERE / "read_clocks.py"))
    panel = reader["book"](HERE / "dates.json.gz")[0]
    row = panel["runs"][0]
    q = str(reader["Q"])
    assert row["pages"][q] == [[3, reader["W"], 2]]
    row["pages"][q][0][2] = 1
    # An altered date should fail reconstruction even when the pair and writer match.
    sites = {reader[k] for k in ("F", "U", "D", "H", "X", "L", "A", "B", "P")}
    sites.update({32676982, 32674310, 32674307, 32674328})
    labels = {reader["U"]: 1, reader["W"]: 2, reader["A"]: 4}
    args = panel["roster"], labels, sites, row["grants"]
    with pytest.raises(AssertionError):
        reader["verify"](row, *args)
    row["pages"][q][0][2] = 2
    reader["verify"](row, *args)


def test_two_target_inverse_and_third_target_challenge():
    inverse = runpy.run_path(str(PRONGS / "inverse.py"))
    inverse["check"](runpy.run_path(str(PRONGS / "two_targets.py")))
    q = Fraction
    with pytest.raises(AssertionError):
        inverse["solve"]((q(1), q(1)), (q(1), q(1)))
    with pytest.raises(AssertionError):
        inverse["solve"]((q(1), q(1)), (q(2), q(3)))


def test_first_emission_and_neighbour_reconstruction():
    experiment = PRONGS.parent / "target_sign/transport/interference/retained/first_date"
    runpy.run_path(str(experiment / "read.py"))["main"]()


def test_neighbour_decoder_keeps_complete_turns_ambiguous():
    experiment = PRONGS.parent / "target_sign/transport/interference/retained/first_date"
    decode = runpy.run_path(str(experiment / "decode.py"))["decode"]
    assert decode([0, 0, 0], [1, 1, 1]) == (4, None)
    for first in range(3):
        for payments in range(16):
            seen = [0, 0, 0]
            for i in range(payments):
                seen[(first + i) % 3] += 1
            reply = (first + payments) % 3
            expected = (1 + payments, first)
            assert decode([0, 0, 0], seen, reply) == expected
            if payments % 3:
                assert decode([0, 0, 0], seen) == expected
                with pytest.raises(AssertionError):
                    decode([0, 0, 0], seen, (reply + 1) % 3)
