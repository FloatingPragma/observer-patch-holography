"""Read the same charged stock in a staged electric write and reunion."""

import argparse
from fractions import Fraction as F
from itertools import pairwise
import json
from pathlib import Path

import sympy as sp

from model.experiments.joined_seam.replay import DOUBLE, VACANT, WEAK_DOWN, WEAK_UP, charged_write
from ....electric import CHARGE_THIRDS, ElectricField, flux_after, repair_terms, swap_term
from ...row_09.field_source_threshold import closed_loop
from ..measurement_audit.field_proxy import graph_for


HERE = Path(__file__).resolve().parent
CAMERAS = HERE.parents[6] / "large-defect-collider/docs/LSS/data/player-electric"
SOURCE, RECEIVER, PARTNER = 1597149965, 1597149962, 1597149967
RIM = [RECEIVER, 1597149963, 1597149960, 1597150008, 1597150011, 1597150009]
REFERENCE = [SOURCE, 1597149957, 1597149959, 1597149956]
CLOCK = [1597149964, 1597149953, 1597149570, 1597149582, 1597149577, 1597149958]
CALENDAR = [3, -7, 7, -3]
OPEN_CONTROL = [3, -7, -3, 7]


def form(coin):
    """Select the measured lower at the original vacancy–double preparation's double end."""
    tree = list(pairwise(REFERENCE))
    edges = [*closed_loop(RIM), (SOURCE, RECEIVER), (SOURCE, PARTNER), *tree]
    stocks = dict.fromkeys((owner for edge in edges for owner in edge), VACANT)
    stocks[SOURCE] = DOUBLE
    for label, owner in enumerate(REFERENCE[1:], 1):
        stocks[owner] = label
    initial = dict(zip(tree, (-3, -2, -1), strict=True))
    field = ElectricField(edges, initial, faces=[RIM])
    born, = (term for term in repair_terms(DOUBLE, VACANT)
             if term.collar[0] == coin and (term.left, term.right) == (WEAK_DOWN, WEAK_UP))
    field.apply_term(SOURCE, PARTNER, born)
    stocks[SOURCE], stocks[PARTNER] = born.left, born.right
    assert field.enclosed([SOURCE]) == -3 and born.flux == 0
    return edges, initial, stocks


def stage_rim(edges, initial, born, stage, dwell, calendar, *, timing_reader=None):
    coin, contrast, home, peer, branch_flux = stage
    assert contrast == 1
    field = ElectricField(edges, {**initial, (SOURCE, RECEIVER): branch_flux}, faces=[RIM])
    stocks = {**born, SOURCE: home, RECEIVER: peer}
    assert all(field.enclosed([owner]) == CHARGE_THIRDS[stock] for owner, stock in stocks.items())
    rim_edges = closed_loop(RIM)
    clock_edges = closed_loop(CLOCK)
    clock = ElectricField(clock_edges, dict.fromkeys(clock_edges, 1), faces=[CLOCK])
    clock_before = clock.read(*clock_edges[0]), F(0)
    clock_b = F(0)
    magnetic = F(0)
    position = 0
    for hops in [0] * dwell + calendar:
        for _ in range(abs(hops)):
            arrival = (position + (1 if hops > 0 else -1)) % len(RIM)
            a, b = RIM[position], RIM[arrival]
            term = swap_term(stocks[a], stocks[b], field.read(a, b))
            assert term.amplitude == 1
            field.apply_term(a, b, term)
            stocks[a], stocks[b] = term.left, term.right
            if timing_reader is not None:
                timing_reader("exchange", (a, b), stocks, field)
            position = arrival
        for a, b in [(SOURCE, PARTNER), rim_edges[position]]:
            before = (stocks[a], stocks[b])
            term, = repair_terms(*before, field.read(a, b))
            assert (term.left, term.right, term.amplitude, term.collar) == (*before, 1, None)
            assert term.flux == term.prior_flux
            field.apply_term(a, b, term)
        prior = [field.read(*edge) for edge in rim_edges]
        magnetic -= F(sum(prior), 3)
        field.step()
        if timing_reader is not None:
            timing_reader("face", rim_edges[position], stocks, field)
        assert [field.read(*edge) - old for edge, old in zip(rim_edges, prior, strict=True)] == [magnetic / 3] * len(RIM)
        clock_b -= sum(clock.read(*edge) for edge in clock_edges) / 3
        clock.step()
    assert position == 0 and stocks == {**born, SOURCE: home, RECEIVER: peer}
    assert all(field.enclosed([owner]) == CHARGE_THIRDS[stock] for owner, stock in stocks.items())
    assert field.read(SOURCE, RECEIVER) == branch_flux
    assert all(field.read(*edge) == initial.get(edge, 0) for edge in edges
               if edge not in rim_edges and edge != (SOURCE, RECEIVER))
    returned_code = (coin, contrast, stocks[SOURCE], stocks[RECEIVER], field.read(SOURCE, RECEIVER))
    assert returned_code == stage
    # The adjoint removes the very same termwise electric displacement.
    assert field.read(SOURCE, RECEIVER) + flux_after(home, peer, WEAK_DOWN, VACANT) == 0
    return {
        "stagedCoin": coin, "chargedAperture": SOURCE if home == WEAK_DOWN else RECEIVER,
        "stagedLinkThirds": str(branch_flux), "rimAndMagneticThirds": [
            str(value) for value in [*(field.read(*edge) for edge in rim_edges), magnetic]
        ],
        "clockBefore": list(map(str, clock_before)),
        "clockAfter": [str(clock.read(*clock_edges[0])), str(clock_b)],
    }


def decode_clock(word):
    observed = tuple(map(F, word))
    electric, magnetic = F(1), F(0)
    for tick in range(15):
        if observed == (electric, magnetic):
            return tick
        magnetic -= 2 * electric
        electric += magnetic / 3
    raise ValueError("Reference clock is outside the calibrated window")


def read_reunion(stage_columns, arms, phase=1, record_path=False):
    """Use the staged write's adjoint on the two electric-dressed alternatives."""
    left, right = [amplitude * sp.conjugate(amplitude) for amplitude in stage_columns.values()]
    assert left == right == sp.Rational(1, 2)
    coherent = not record_path and arms[0]["rimAndMagneticThirds"] == arms[1]["rimAndMagneticThirds"]
    cross = 2 * left * right if coherent else 0
    return [str(left ** 2 + right ** 2 + cross * sp.re(z))
            for z in [phase, -sp.I * phase]]


def staged_columns():
    """Check the electric-dressed staging against all possible blank inputs."""
    seen = set()
    for left in range(len(CHARGE_THIRDS)):
        for right in range(len(CHARGE_THIRDS)):
            column = {
                (*basis, flux_after(left, right, *basis[2:])): amplitude
                for basis, amplitude in charged_write(left, right).items()
            }
            assert seen.isdisjoint(column)
            assert sum(value * value.conjugate() for value in column.values()) == 1
            seen.update(column)
            if (left, right) == (WEAK_DOWN, VACANT):
                selected = column
    return selected


def study():
    rows, graph = graph_for(CAMERAS, "face")
    contacts = [(SOURCE, PARTNER), (SOURCE, RECEIVER), *closed_loop(RIM), *closed_loop(CLOCK),
                *pairwise(REFERENCE)]
    assert all(b in graph[a] for a, b in contacts)
    source_slot = rows[SOURCE][4].index(RECEIVER)
    formation_slot = rows[SOURCE][4].index(PARTNER)
    assert (rows[SOURCE][6][source_slot], rows[SOURCE][7][source_slot]) == (1, 2)
    assert (rows[SOURCE][6][formation_slot], rows[SOURCE][7][formation_slot]) == (18, 1)
    assert set(CLOCK).isdisjoint(RIM + REFERENCE + [PARTNER])
    stage_columns = staged_columns()
    assert list(stage_columns) == [(0, 1, VACANT, WEAK_DOWN, 3), (1, 1, WEAK_DOWN, VACANT, 0)]
    panels = []
    for coin in (0, 1):
        for dwell, calendar in [(0, CALENDAR), (5, CALENDAR), (10, CALENDAR), (0, OPEN_CONTROL)]:
            edges, initial, born = form(coin)
            arms = [stage_rim(edges, initial, born, stage, dwell, calendar) for stage in stage_columns]
            elapsed = [decode_clock(arm["clockAfter"]) - decode_clock(arm["clockBefore"]) for arm in arms]
            assert elapsed == [dwell + 4, dwell + 4]
            probabilities = {
                "quiet": read_reunion(stage_columns, arms),
                "suppliedQuarter": read_reunion(stage_columns, arms, phase=sp.I),
                "unreadPath": read_reunion(stage_columns, arms, record_path=True),
            }
            expected = (["1", "1/2"], ["1/2", "1"]) if calendar == CALENDAR else (["1/2", "1/2"], ["1/2", "1/2"])
            assert (probabilities["quiet"], probabilities["suppliedQuarter"]) == expected
            panels.append({"formationCoin": coin, "dwell": dwell, "calendar": calendar,
                           "referenceElapsed": elapsed, "arms": arms, "blankProbabilitiesXY": probabilities})
    return {"run": "level202-r3000", "release": "20261203-electric-seams-v1",
            "manifestSha": "4c394867bb29e6f11a783817708eb7e04e65405d9b2185c72eda04bb01a3bb47",
            "tagApertures": [SOURCE, RECEIVER], "heldPartner": PARTNER, "rim": RIM,
            "references": REFERENCE, "clock": CLOCK, "panels": panels,
            "attachment": "Commissioned coherent Gauss dressing at the intermediate write. Completed quiet contacts and the booked exchanges use the registered terms. Phase-free field lift, independent apparatus clock and modeled adjoint readout. No proper-duration contrast acquired."}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--verify", action="store_true")
    args = parser.parse_args()
    encoded = json.dumps(study(), indent=2) + "\n"
    if args.verify:
        if (HERE / "staged-echo.json").read_text() != encoded:
            raise ValueError("Staged echo receipt differs")
        print("Verified same-charge electric staging, all reunion fields and the clock and phase controls.")
    else:
        print(encoded, end="")
