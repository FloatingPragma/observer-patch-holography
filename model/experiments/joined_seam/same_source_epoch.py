"""Exact intercell repair, carried-clock and programmed-current comparisons."""

import argparse
from itertools import product
import json
from pathlib import Path

import sympy as sp

from model.executable_model.carrier import federation
from .replay import DOUBLE, LOADS, PORT_CHARGES, VACANT, WEAK_DOWN, WEAK_UP, charged_write
from .running_clock import certify_lift, material_rate


PORTS = (1, 0, 82)
INTERNAL = (1, 0)
GATEWAY = (1, 82)
BASIS = tuple(word for word in product(range(len(LOADS)), repeat=3)
              if sum(LOADS[stock] for stock in word) == 2)


def ready(word, edge):
    left, right = (word[PORTS.index(port)] for port in edge)
    return abs(LOADS[left] - LOADS[right]) == 2


def local_write(word, edge):
    i, j = (PORTS.index(port) for port in edge)
    column = {}
    for (coin, contrast, left, right), amplitude in charged_write(word[i], word[j]).items():
        result = list(word)
        result[i], result[j] = left, right
        column[(tuple(result), coin, contrast)] = amplitude
    return column


def complete_epoch(arrivals, priority):
    assert set(arrivals) == set(priority) == {INTERNAL, GATEWAY}
    result = {}
    for word in BASIS:
        winner = next((edge for edge in priority if ready(word, edge)), None)
        result[word] = (winner, local_write(word, winner) if winner else {(word, None, None): sp.Integer(1)})
    return result


def check_complete_settlement(columns):
    support = set()
    committed = 0
    for source, (edge, column) in columns.items():
        assert sum(weight**2 for weight in column.values()) == 1
        tagged_rows = {(edge, *row) for row in column}
        assert support.isdisjoint(tagged_rows)
        support.update(tagged_rows)
        committed += int(edge is not None)
        assert bool(edge) == any(ready(source, seam) for seam in (INTERNAL, GATEWAY))
        for output, _, _ in column:
            assert sum(PORT_CHARGES[x] for x in output) == sum(PORT_CHARGES[x] for x in source)
            assert sum(LOADS[x]**2 for x in source) - sum(LOADS[x]**2 for x in output) == 2 * bool(edge)
            assert not any(ready(output, seam) for seam in (INTERNAL, GATEWAY))
            # The repeat takes the quiet leaf, with both material and already
            # committed word left intact. A marked collar is never reopened.
            assert columns[output] == (None, {(output, None, None): 1})
    return committed


def exchange(packet, edge):
    """The exact π swap on a blank collar, with accepted records retained."""
    winner, column = packet
    assert winner != edge
    i, j = (PORTS.index(port) for port in edge)
    moved = {}
    for (word, coin, contrast), weight in column.items():
        result = list(word)
        result[i], result[j] = word[j], word[i]
        moved[(tuple(result), coin, contrast)] = weight
    return winner, moved


def source_double(port):
    return tuple(DOUBLE if p == port else VACANT for p in PORTS)


def phase_packet(columns, sign, winner):
    # A native π/2 contact on the two possible double positions produces
    # these two relative phases, up to a common scalar.
    sources = [source_double(port) for port in winner]
    high, lows = (columns[s] for s in sources)
    assert high[0] == lows[0] == winner
    column = {row: weight / sp.sqrt(2) for row, weight in high[1].items()}
    column.update({row: sign * sp.I * weight / sp.sqrt(2) for row, weight in lows[1].items()})
    return winner, column


def phase_records(packet):
    # Compare (|d=+2> ± i |d=-2>)/sqrt(2) without resolving the coin or
    # stock. The native unwrite and half-contact address read gives
    # these same weights on the two accepted double columns.
    _, column = packet
    weights = [sp.Integer(0), sp.Integer(0)]
    for word, coin in {(word, coin) for word, coin, _ in column}:
        plus = column.get((word, coin, 2), 0)
        minus = column.get((word, coin, -2), 0)
        for k, sign in enumerate((1, -1)):
            amplitude = (plus - sign * sp.I * minus) / sp.sqrt(2)
            weights[k] += sp.simplify(amplitude * sp.conjugate(amplitude))
    assert sum(weights) == 1
    return list(map(str, weights))


def weak_pair_reader(packet):
    """Check the two rails carry the original antisymmetric weak stock."""
    _, column = packet
    positions = (0, 82)
    a, b = (PORTS.index(p) for p in positions)
    for word, coin, contrast in column:
        assert {word[a], word[b]} == {WEAK_UP, WEAK_DOWN} and word[0] == VACANT
        swapped = list(word)
        swapped[a], swapped[b] = word[b], word[a]
        assert column[(tuple(swapped), coin, contrast)] == -column[(word, coin, contrast)]
    assert sum(sp.simplify(w*sp.conjugate(w)) for w in column.values()) == 1
    return positions


def programme_outcomes():
    """Return and refusal law when the active weak stock has the other rail as reference."""
    z = (1 + sp.I) / sp.sqrt(2)
    c = z.as_real_imag()[0]
    output = {}
    for armed in (False, True):
        first, second = [1] * 5, [-1] * 5
        if armed:
            first[4], second[3] = -1, 1
        coefficients = [1/sp.sqrt(2), -1/sp.sqrt(2)]
        survives = sp.Integer(1)
        refused = []
        for bank in (first, second):
            for anchor, sign in enumerate(bank):
                coefficients = [sp.simplify(a if anchor == i else a*c*z**(-sign))
                                for i, a in zip((3, 4), coefficients, strict=True)]
                weight = sp.simplify(sum(a*sp.conjugate(a) for a in coefficients))
                refused.append(str(survives-weight))
                survives = weight
        u, v = coefficients
        parities = [(u-v)/sp.sqrt(2), (u+v)/sp.sqrt(2)]
        readout = [sp.simplify(a*sp.conjugate(a)) for a in parities]
        assert sum(readout) + sum(map(sp.sympify, refused)) == 1
        assert readout == ([0, sp.Rational(1, 256)] if armed else [sp.Rational(1, 256), 0])
        output["armed" if armed else "idle"] = {
            "physical_exposures_in_pi_units": ["1/2" if s == 1 else "3/2" for s in first+second],
            "raw_first_refusal_weights": refused,
            "raw_antisymmetric_and_symmetric_weights": list(map(str, readout)),
        }
    return output


def clock_records(exposure):
    angle = 2 * material_rate() * exposure * sp.pi
    return {"exposure_in_pi_units": exposure, "angle": str(sp.expand(angle)),
            "cosine_read": [str((1+d*sp.cos(angle))/2) for d in (1,-1)],
            "sine_read": [str((1+d*sp.sin(angle))/2) for d in (1,-1)]}


def stale_ready_test():
    # An older gateway-ready snapshot still says yes after the internal
    # write. The lawful fresh query sees +1 and gives no second commit.
    occupancy = (WEAK_UP, WEAK_DOWN, VACANT)
    assert ready(source_double(PORTS[0]), GATEWAY) and not ready(occupancy, GATEWAY)
    raw = {}
    for (word, coin, contrast), amplitude in local_write(occupancy, GATEWAY).items():
        assert contrast == 1
        raw[str(coin)] = {"raw": str(amplitude**2),
                          "terminal_loads": [LOADS[stock] for stock in word],
                          "unlicensed_written_contrast": contrast}
    assert all(entry["raw"] == "1/2" for entry in raw.values())
    flight = []
    sharp = source_double(PORTS[0])
    for booked in (INTERNAL, GATEWAY):
        _, moved = exchange((None, {(sharp, None, None): 1}), booked)
        current, _, _ = next(iter(moved))
        live = ready(current, GATEWAY)
        contrast = LOADS[current[0]] - LOADS[current[2]]
        signed_writes = sorted({d for _, _, d in local_write(current, GATEWAY)}) if live else []
        flight.append({"booked_pi_swap": list(booked), "snapshot_signed_contrast": 2,
                       "fresh_signed_contrast": contrast, "fresh_ready": live,
                       "signed_contrasts_written_on_fresh_commit": signed_writes})
    assert flight[0]["fresh_signed_contrast"] == 0 and not flight[0]["fresh_ready"]
    assert flight[1]["fresh_ready"] and flight[1]["signed_contrasts_written_on_fresh_commit"] == [-2]
    return {"fresh_read": {"disagreement": 1, "second_commit_probability": "0"},
            "stale_force_output": raw, "flight_between_check_and_commit": flight}


def run():
    hardware = federation(0)
    assert tuple(sorted(INTERNAL)) in hardware.seams and GATEWAY in hardware.external
    assert (0, 5) in hardware.seams and (0, 82) not in hardware.seams
    assert len(BASIS) == 78
    certify_lift()
    required = (INTERNAL, GATEWAY)
    settled = {}
    for priority in (required, required[::-1]):
        forward = complete_epoch(required, priority)
        reverse = complete_epoch(required[::-1], priority)
        assert forward == reverse
        assert check_complete_settlement(forward) == 3
        settled[priority] = forward

    local_phases = {str(priority[0]): [phase_records(phase_packet(columns, sign, priority[0])) for sign in (1,-1)]
                    for priority, columns in settled.items()}
    assert all(readout == [["1","0"],["0","1"]] for readout in local_phases.values())
    coherent = [exchange(phase_packet(settled[required], sign, INTERNAL), GATEWAY) for sign in (1, -1)]
    assert [weak_pair_reader(packet) for packet in coherent] == [(0,82)]*2
    assert [phase_records(packet) for packet in coherent] == [["1","0"],["0","1"]]
    sharp = source_double(PORTS[0])
    order_controls = []
    for before, after in (required, required[::-1]):
        _, before_column = exchange((None, {(sharp, None, None): 1}), before)
        initial, _, _ = next(iter(before_column))
        winner, packet = exchange(settled[required][initial], after)
        assert winner == before and weak_pair_reader((winner, packet)) == (0,82)
        assert {contrast for _, _, contrast in packet} == {-2}
        order_controls.append({"before": list(before), "after": list(after),
                               "ordered_written_flags": [int(winner == edge) for edge in required]})

    return {
        "wedge_requests_in_fixed_priority_order": [list(edge) for edge in required],
        "complete_blank_input_columns": len(BASIS),
        "accepted_columns": 3,
        "quiet_columns": 75,
        "branch_map_equality_for_reverse_arrivals_and_both_priorities": True,
        "settled_pass_again_commits": 0,
        "local_phase_records_by_winning_seam": local_phases,
        "joined_coherent_record_factors": {
            "programme": programme_outcomes(),
            "clock": clock_records(12),
            "clock_time_padded_after_first_refusal": True,
            "accepted_seam": list(INTERNAL),
            "code_and_reference_ports": [0,82],
            "phase_plus_and_minus_weights_by_source": [phase_records(packet) for packet in coherent],
        },
        "stale_ready": stale_ready_test(),
        "flight_interleave": {
            "arms": order_controls,
            "same_clock_factors": clock_records(13),
            "same_code_and_reference_ports": [0,82],
            "same_signed_contrast": -2,
            "same_current_records_as_in_joined_coherent_factors": True,
            "protected_written_address_total_variation": "1",
        },
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true")
    args = parser.parse_args()
    record = json.dumps(run(), indent=2) + "\n"
    if args.check:
        assert Path(__file__).with_name("same_source_epoch_records.json").read_text() == record
    else:
        print(record, end="")
