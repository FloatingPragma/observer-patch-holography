"""Exact two-rail current appointment after a protected repair and handoff."""

import argparse
from itertools import product
import json
from pathlib import Path

import sympy as sp

from model.executable_model.carrier import federation
from .custody_response import HALF, booked_word
from .program_turn import SIZE, oriented_bank_rank
from .replay import KAPPA, VACANT
from .same_source_epoch import (
    GATEWAY, INTERNAL, PORTS, clock_records, complete_epoch, exchange,
    phase_packet, phase_records, source_double, weak_pair_reader,
)


SERVICE = (1, 8)
ROUTE = ((0, 5), (5, 1), (82, 83))
RECORDS = Path(__file__).with_name("tied_appointment_records.json")
CODE_ID = sp.eye(SIZE)
RAIL_SWAP = sp.kronecker_product(sp.Matrix([[0, 1], [1, 0]]), CODE_ID)
IDENTITY = sp.eye(2 * SIZE)
SPLIT = (IDENTITY + sp.I * RAIL_SWAP) / sp.sqrt(2)


def check_repair_and_route():
    """Verify the material and collar factors prior to the split."""
    priorities = (INTERNAL, GATEWAY)
    epoch = complete_epoch(priorities, priorities)
    assert epoch == complete_epoch(priorities[::-1], priorities)
    assert all(len(set(edge) & set(INTERNAL)) < 2 for edge in ROUTE)
    checks = []
    for sign in (1, -1):
        packet = exchange(phase_packet(epoch, sign, INTERNAL), GATEWAY)
        assert weak_pair_reader(packet) == (0, 82)
        assert phase_records(packet) == (["1", "0"] if sign == 1 else ["0", "1"])
        _, column = packet
        for stock, _, _ in column:
            routed = dict(zip(PORTS, stock, strict=True)) | {5: VACANT, 83: VACANT}
            for a, b in ROUTE:
                routed[a], routed[b] = routed[b], routed[a]
            assert (routed[1], routed[83]) == (stock[1], stock[2])
            assert all(routed[port] == VACANT for port in (0, 5, 82))
        checks.append(phase_records(packet))
    return checks


def contact(anchor, duration):
    """Return operator and alternative programme-read effects for one contact."""
    assert (KAPPA * duration) % 2 == 0
    stay = (1 - sp.I) / 2 if duration == HALF else (1 + sp.I) / 2
    diagonal = [stay] * (2 * SIZE)
    diagonal[anchor] = 1
    returned = sp.diag(*diagonal)
    alternatives = {}
    for ray in range(SIZE):
        if ray != anchor:
            effect = sp.zeros(2 * SIZE)
            effect[ray, ray] = HALF
            alternatives[str(ray)] = effect
    alternatives["vacant"] = sp.diag(sp.zeros(SIZE), HALF * CODE_ID)
    assert (returned.H * returned + sum(alternatives.values(), sp.zeros(2 * SIZE))).expand() == IDENTITY
    return returned, alternatives


def route_preflight():
    protected_route = {tuple(sorted(edge)) for edge in (GATEWAY, SERVICE, *ROUTE)}
    source = source_double(1)
    reads = {}
    for name, priority in (("internal_first", (INTERNAL, GATEWAY)), ("gateway_first", (GATEWAY, INTERNAL))):
        winner, _ = complete_epoch(priority, priority)[source]
        assert winner == priority[0]
        written = tuple(sorted(winner))
        available = written not in protected_route
        assert available == (winner == INTERNAL)
        reads[name] = {
            "public_commit_address": written,
            "route_read": "available" if available else "refused_written_collar",
        }
    return reads


def first_weak_offer():
    first_contacts = booked_word(True)[:4]
    assert [anchor for anchor, _ in first_contacts] == [0, 1, 2, 3]
    returned, _ = contact(*first_contacts[-1])
    effect = (returned.H * returned).expand()
    after = (effect[3, 3] + effect[4, 4]) / 2
    before = HALF  # Each uncommitted endpoint is orthogonal to the programme ray.
    assert after == sp.Rational(3, 4)
    return {
        "first_weak_return_given_first_three_colour_returns": {"before_commit": before, "after_commit": after},
        "raw_first_refusal_at_fourth_contact": {"before_commit": HALF**3 * (1 - before),
                                               "after_commit": HALF**3 * (1 - after)},
    }


def programme_instrument(arms):
    """The first refusal is terminal, and each branch gets the same final clock."""
    prefix = SPLIT
    refused = []
    elapsed = HALF
    for armed in arms:
        word = booked_word(armed)
        assert sum(duration for _, duration in word) == 10
        for anchor, duration in word:
            elapsed += duration
            returned, alternatives = contact(anchor, duration)
            refused.append((elapsed, anchor, {
                outcome: (prefix.H * effect * prefix).expand()
                for outcome, effect in alternatives.items()
            }))
            prefix = (returned * prefix).expand()
        prefix = RAIL_SWAP * prefix
        elapsed += 1
    elapsed += 3 * HALF
    assert elapsed == 24
    success = (SPLIT.H * prefix).expand()
    total = sum((effect for _, _, outcomes in refused for effect in outcomes.values()), sp.zeros(2 * SIZE))
    assert (total + success.H * success).expand() == IDENTITY
    return success, refused


def compare(arms):
    success, refused = programme_instrument(arms)
    arm_unitary = sp.diag(sp.I, 1, 1, -sp.I, 1)
    expected = sp.diag(*(arm_unitary if armed else CODE_ID for armed in arms))
    assert success == (SPLIT.H * expected * SPLIT / 512).expand()
    # Active weak member at port 1, original weak partner at port 83.
    pair = sp.zeros(2 * SIZE, 2)
    pair[3, 1], pair[4, 0] = 1 / sp.sqrt(2), -1 / sp.sqrt(2)
    arrived = success * pair
    reads = {}
    for rail, port in enumerate(GATEWAY):
        stock = arrived[rail * SIZE:(rail + 1) * SIZE, :]
        anti = ((stock[3, 1] - stock[4, 0]) / sp.sqrt(2)).expand()
        anti_weight = sp.expand(anti * sp.conjugate(anti))
        weight = sp.trace(stock.H * stock).expand()
        reads[str(port)] = {"antisymmetric": anti_weight, "other": weight - anti_weight}

    tape = [{
        "elapsed_since_split_in_pi_units": str(elapsed),
        "offered_programme_ray": anchor,
        "first_refusal_by_observed_ray": {
            outcome: sp.trace(pair.H * effect * pair).expand()
            for outcome, effect in outcomes.items()
        },
    } for elapsed, anchor, outcomes in refused]
    success_weight = sum(weight for rail in reads.values() for weight in rail.values())
    refusal_weight = sum(weight for entry in tape for weight in entry["first_refusal_by_observed_ray"].values())
    assert success_weight == HALF**18 and success_weight + refusal_weight == 1
    return {"raw_successful_location_and_parity": reads, "first_refusals": tape}


def run():
    hardware = federation(0)
    assert {tuple(sorted(edge)) for edge in (*ROUTE, SERVICE)} <= set(hardware.seams)
    assert GATEWAY in hardware.external
    # Every separately observable return flag is a programme ray match.
    # With the active stock unmeasured, both rails share the successful map.
    comparisons = {name: compare(arms) for name, arms in {
        "tied_idle": (False, False), "tied_armed": (True, True),
        "untied_first_only_control": (True, False),
    }.items()}
    reads = {name: result["raw_successful_location_and_parity"] for name, result in comparisons.items()}
    assert reads["tied_idle"]["1"] == {"antisymmetric": HALF**18, "other": 0}
    assert reads["tied_armed"]["1"] == {"antisymmetric": HALF**19, "other": HALF**19}
    assert all(reads[name]["82"] == {"antisymmetric": 0, "other": 0} for name in ("tied_idle", "tied_armed"))
    assert sum(reads["untied_first_only_control"]["82"].values()) == HALF**20
    rank = oriented_bank_rank()["booked_programme_rank"]
    assert rank == 12
    return {
        "protected_repair_address": tuple(sorted(INTERNAL)),
        "protected_phase_reads_after_handoff": check_repair_and_route(),
        "route_preflight_from_public_repair_flags": route_preflight(),
        "record_distinguishing_programme_before_and_after_commit": first_weak_offer(),
        "first_handoff_then_fixed_route": (GATEWAY, *ROUTE),
        "interferometer_rails": GATEWAY,
        "programme_contacts": SERVICE,
        "success_probability": HALF**18,
        "common_code_tangent_rank_on_tied_menu": rank,
        "clock_on_every_terminal_leaf": clock_records(29),
        "comparisons": comparisons,
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true")
    args = parser.parse_args()
    output = json.dumps(run(), default=str, indent=2) + "\n"
    if args.check:
        if output != RECORDS.read_text():
            raise SystemExit(f"Exact replay differs from {RECORDS.name}")
        print(f"Exact replay matches {RECORDS.name}")
    else:
        print(output, end="")
