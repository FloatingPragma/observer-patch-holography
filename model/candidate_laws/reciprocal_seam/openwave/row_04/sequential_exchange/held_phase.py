"""Predict the next exchange-parity bit after two quiet services and a controlled phase."""

import json

import sympy as sp

from ....electric import DOUBLE, VACANT, repair_terms
from .router import ExchangeParityMeter, WEAK_DOWN, require, witness


def quiet_service(words, edge):
    """Recover the amplitudes and complete local records of one booked quiet repair."""
    operation = sp.zeros(len(words))
    for j, (stocks, fluxes) in enumerate(words):
        (term,) = repair_terms(stocks[edge], stocks[edge + 1], fluxes[edge])
        require(term.collar is None, "A quiet contact wrote a distinguishing collar")
        new_stocks = stocks[:edge] + (term.left, term.right) + stocks[edge + 2:]
        new_fluxes = fluxes[:edge] + (term.flux,) + fluxes[edge + 1:]
        operation[words.index((new_stocks, new_fluxes)), j] = term.amplitude
    require(operation == sp.eye(len(words)), "Quiet contact changed the phase or dressed stock")
    return operation


def transitions(left, right):
    meter = ExchangeParityMeter(left, right)
    words = meter.words
    signs = ("odd", "even")
    first_order = sp.diag(*(int(stocks[2] == WEAK_DOWN) for stocks, _ in words))
    quiet = quiet_service(words, 0) * quiet_service(words, 2)

    # On a unit-modulus phase z the adjoint carries 1/z. This leaves all arithmetic exact.
    z = sp.Symbol("z", nonzero=True)
    local_phase = sp.diag(*(z if stocks[1] == WEAK_DOWN else 1 for stocks, _ in words))
    unitary = local_phase * quiet
    expected_same = (2 + z + 1 / z) / 4
    tables = {}
    for collar, birth in meter.collars.items():
        selected = first_order * birth
        herald_weight = (selected.H * selected)[0]
        require(herald_weight == sp.Rational(1, 4), "Unexpected joint collar and charge herald")
        opening = selected * selected.H / herald_weight
        first_readings = meter.read(opening)
        for first, sign in enumerate(signs):
            reading = first_readings[sign]
            require(reading.probability == sp.S.Half, "First sign should be fair on the selected order")
            continued = unitary * reading.surviving * unitary.subs(z, 1 / z).T / reading.probability
            second_readings = meter.read(continued)
            second = [sp.factor(second_readings[outcome].probability) for outcome in signs]
            require(sp.simplify(sum(second) - 1) == 0, "Incomplete conditional second reading")
            require(sp.simplify(second[first] - expected_same) == 0, "Unexpected phase fringe")
            # Offset delta means applying the calibrated -delta comparison before the second read.
            for label, source_turn in (("quiet_only", 1), ("positive_reference", sp.I),
                                       ("plus_pi_3", (1 + sp.I * sp.sqrt(3)) / 2),
                                       ("minus_pi_3", (1 - sp.I * sp.sqrt(3)) / 2)):
                for setting, reference in (("in_phase", 1), ("quarter_phase", -sp.I)):
                    row = [sp.simplify(sp.expand_complex(p.subs(z, source_turn * reference)))
                           for p in second]
                    key = (label, setting, first)
                    require(tables.setdefault(key, row) == row, f"Readings depend on collar {collar}")
    return tables


def replay():
    source = witness()
    readings = transitions(DOUBLE, VACANT)
    require(readings == transitions(VACANT, DOUBLE), "Opening orientation changes the fringe")
    # Fix and cross-check both analyzer settings on reference launches before the two held launches.
    for reference, aligned in (("quiet_only", "in_phase"), ("positive_reference", "quarter_phase")):
        for setting in ("in_phase", "quarter_phase"):
            for first in (0, 1):
                expected_repeat = 1 if aligned == setting else sp.S.Half
                require(readings[reference, setting, first][first] == expected_repeat,
                        "Reference launch failed to identify the analyzer setting")
    results = {}
    for label in ("quiet_only", "positive_reference", "plus_pi_3", "minus_pi_3"):
        results[label] = {
            setting: [[str(p) for p in readings[label, setting, first]] for first in (0, 1)]
            for setting in ("in_phase", "quarter_phase")
        }
    # These signed held forecasts use only the two calibrated settings.
    for label, sign in (("plus_pi_3", 1), ("minus_pi_3", -1)):
        expected = {"in_phase": sp.Rational(3, 4), "quarter_phase": (2 + sign * sp.sqrt(3)) / 4}
        for setting, same in expected.items():
            for first in (0, 1):
                row = readings[label, setting, first]
                require(sp.simplify(row[first] - same) == 0, "Held signed phase prediction failed")
    return {"source": source, "quiet_bookings": ["B-D", "C-A"],
            "scope": "Matched simulation with a commissioned parity meter and phase settings. "
                     "These two native quiet operations count contacts, with no duration calibration.",
            "preparation": "Retain either birth collar and select the sharp order with B down.",
            "first_odd_even_given_order": ["1/2", "1/2"],
            "source_control": "Multiply down at A by exp(i phi) on a matched preparation.",
            "analyzer_offsets": {"in_phase": "0", "quarter_phase": "pi/2, subtracted before read"},
            "conditional_law": "P(second = first) = (1 + cos(phi - delta))/2",
            "row_order": "first odd, first even", "column_order": "second odd, second even",
            "phase_law_after_quiet_bookings": results}


if __name__ == "__main__":
    print(json.dumps(replay(), indent=2))
