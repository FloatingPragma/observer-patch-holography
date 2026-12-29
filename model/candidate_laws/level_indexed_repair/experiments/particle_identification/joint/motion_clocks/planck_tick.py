"""Test the constant-receipt calibration on two tours and two interleaved clocks."""

from fractions import Fraction
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
TRIANGLE = (
    HERE.parents[2]
    / "transverse_survey/reciprocal_beams/boundary_range/free_return/triangle_clock"
)


def readings(study):
    return json.loads((TRIANGLE / study / "readings.json").read_text())["1503"]


def overlap():
    tour = readings("face_height/apex_clock/free_paths")["overlappingWitness"]
    assert (tour["mask"], tour["grant"]) == (1, 40)
    assert tour["path"] == [11, 2, 9, 2, 11, 22, 39, 20, 9]
    tickets = tour["tickets"]
    assert len(tickets) == len(tour["path"]) - 1
    for i, (ticket, debit, credit) in enumerate(tickets):
        assert ticket[0] == debit[0] == tour["path"][i]
        assert credit[0] == tour["path"][i + 1]
    for home, start, end, send, receive in (
        (11, 0, 3, 1988, 1989),
        (9, 2, 7, 1963, 1964),
    ):
        debit, credit = tickets[start][1], tickets[end][2]
        assert (debit[0], debit[2]) == (home, send)
        assert (credit[0], credit[2]) == (home, receive)
        assert credit[1] == debit[1] + 1 and receive == send + 1
    # In an inertial landmark's frame, an out-and-back to a fixed landmark
    # covers at least 2r. The return is the receipt that ends the click.
    max_separation_in_planck_lengths = Fraction(1, 2)
    print(
        f"Assuming a causal round trip in one Planck click: r/l_P <= {max_separation_in_planck_lengths}."
    )


def clocks():
    panel = readings("source_clock_exchange")["10"]["singleGrant"]
    a, b = panel["cycles"]
    assert [row[-1] for row in a["events"]] == [1932, 1905, 1907, 1933]
    assert [row[-1] for row in b["events"]] == [1907, 1933, 1935, 1908]
    assert a["events"][2:] == b["events"][:2]
    for cycle in (a, b):
        assert {e[0] for e in cycle["events"]} == {36}
        assert (cycle["callerGaps"], cycle["targetGaps"]) == (1, 2)
    # In 0's units, the first pair of 47 gaps must fit inside one tick.
    # The following 47 gap must enclose two full ticks. The witness approaches
    # the strict factor-of-four bound as the two positive outside delays shrink.
    slack = Fraction(1, 100)
    first, mid, end = slack, 1 - slack, 3 + slack
    assert 0 < first < mid < 1 < 3 < end
    early, late = (mid - first) / 2, end - mid
    assert late / early == Fraction(202, 49) > 4
    print(
        "Grant 36: in observer 0's units the later 47 gap exceeds four times the earlier mean gap."
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    overlap()
    clocks()
