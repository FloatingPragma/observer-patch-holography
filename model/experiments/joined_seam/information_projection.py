"""Exact A3 record comparison on two overlapping joined-seam patches."""

import argparse
from collections import Counter
from fractions import Fraction
from itertools import product
import json
from pathlib import Path

import sympy as sp

from model.executable_model.carrier import federation
from .replay import DOUBLE, VACANT, WEAK_DOWN, WEAK_UP, charged_write
from .same_source_epoch import GATEWAY, INTERNAL, PORTS, complete_epoch, source_double


FLIGHTS = (GATEWAY, (0, 10), (10, 20))
PRIVATE_PORTS = (20, 82)
PATCHES = ((0, 1), (0, 6))
BITS = tuple(product(range(2), repeat=2))


def born(amplitude):
    return Fraction(str(sp.simplify(amplitude * sp.conjugate(amplitude))))


def protected_branches(arrivals, carrier):
    """Keep the accepted collar and deliver the original weak pair."""
    seam, column = complete_epoch(arrivals, (INTERNAL, GATEWAY))[source_double(1)]
    assert seam == INTERNAL
    assert all(tuple(sorted(edge)) in carrier.seams for edge in FLIGHTS)
    assert INTERNAL not in FLIGHTS and INTERNAL[::-1] not in FLIGHTS
    raw = {}
    for (word, coin, contrast), amplitude in column.items():
        assert contrast == 2
        stocks = dict(zip(PORTS, word, strict=True)) | {10: VACANT, 20: VACANT}
        for first, second in FLIGHTS:
            stocks[first], stocks[second] = stocks[second], stocks[first]
        left, right = (stocks[port] for port in PRIVATE_PORTS)
        assert {left, right} == {WEAK_UP, WEAK_DOWN}
        assert all(stocks[port] == VACANT for port in set(stocks) - set(PRIVATE_PORTS))
        raw[(coin, left, right)] = born(amplitude)
    assert len(raw) == 4 and set(raw.values()) == {Fraction(1, 4)}
    return raw


def auxiliary_branches(carrier):
    """Use a separate fresh accepted double write inside each private cell."""
    seams = tuple(next((a, b) for a, b in carrier.seams
                       if a // 12 == b // 12 == port // 12 and port not in (a, b))
                  for port in PRIVATE_PORTS)
    raw = {key: born(amplitude) for key, amplitude in charged_write(DOUBLE, VACANT).items()}
    assert len(raw) == 4 and set(raw.values()) == {Fraction(1, 4)}
    assert {contrast for _, contrast, _, _ in raw} == {2}
    return seams, raw


def measure(source, auxiliary, read_order, second_orientation):
    """Read the stored coin and two commuting local detector records."""
    leaves = {}
    for carrier_branch, branch_a, branch_b in product(source, auxiliary, auxiliary):
        coin, spin_a, spin_b = carrier_branch
        local = ((spin_a, branch_a[0]), (spin_b, branch_b[0]))
        orientations = (WEAK_UP, second_orientation)
        decoded = {}
        for observer in read_order:
            spin, fresh_coin = local[observer]
            decoded[observer] = coin ^ (int(spin == orientations[observer]) & fresh_coin)
        branch = (carrier_branch, branch_a, branch_b)
        leaves[branch] = ((coin, decoded[0], decoded[1]),
                          source[carrier_branch] * auxiliary[branch_a] * auxiliary[branch_b])
    assert len(leaves) == 64 and set(weight for _, weight in leaves.values()) == {Fraction(1, 64)}
    return leaves


def tables(leaves):
    marginals = (Counter(), Counter())
    error_tables = (Counter(), Counter())
    for (coin, first, second), weight in leaves.values():
        marginals[0][coin, first] += weight
        marginals[1][coin, second] += weight
        error_tables[coin][coin ^ first, coin ^ second] += 2 * weight
    return tuple(tuple(table[key] for key in BITS) for table in marginals + error_tables)


def as_strings(table):
    return list(map(str, table))


def run():
    carrier = federation(0)
    shared = set(PATCHES[0]).intersection(PATCHES[1])
    assert shared == {INTERNAL[0] // 12} == {INTERNAL[1] // 12}
    assert tuple(port // 12 for port in PRIVATE_PORTS) == (PATCHES[0][1], PATCHES[1][1])
    seams, auxiliary = auxiliary_branches(carrier)
    arrival_orders = (GATEWAY, INTERNAL), (INTERNAL, GATEWAY)
    read_orders = (0, 1), (1, 0)
    output = {}
    mismatch = Fraction(1, 4)
    independent = tuple((mismatch if first else 1 - mismatch) *
                        (mismatch if second else 1 - mismatch) for first, second in BITS)
    for name, second_orientation in (("aligned", WEAK_DOWN), ("reversed", WEAK_UP)):
        runs = [measure(protected_branches(arrivals, carrier), auxiliary, reads, second_orientation)
                for arrivals, reads in product(arrival_orders, read_orders)]
        assert all(leaves == runs[0] for leaves in runs[1:])
        first, second, given_zero, given_one = tables(runs[0])
        assert first == second == tuple(map(Fraction, ("3/8", "1/8", "1/8", "3/8")))
        assert given_zero == given_one
        assert given_zero[1] + given_zero[3] == given_zero[2] + given_zero[3] == mismatch
        expected = ("5/8", "1/8", "1/8", "1/8") if name == "aligned" else ("1/2", "1/4", "1/4", "0")
        assert given_zero == tuple(map(Fraction, expected))
        output[name] = {
            "complete_leaves_per_order": len(runs[0]),
            "raw_weight_per_leaf": "1/64",
            "marginal_first": as_strings(first),
            "marginal_second": as_strings(second),
            "joint_errors_given_either_shared_bit": as_strings(given_zero),
            "private_record_agreement": str(given_zero[0] + given_zero[3]),
        }
    return {
        "accepted_seam": list(INTERNAL),
        "route_after_commit": [list(edge) for edge in FLIGHTS],
        "observer_cells": [list(patch) for patch in PATCHES],
        "private_read_ports": list(PRIVATE_PORTS),
        "auxiliary_seams": [list(seam) for seam in seams],
        "arrival_orders_checked_per_arm": len(arrival_orders),
        "local_read_orders_checked_per_arrival_order": len(read_orders),
        "table_entry_order": ["00", "01", "10", "11"],
        "independent_joint_extension": as_strings(independent),
        "decoder_arms": output,
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true")
    args = parser.parse_args()
    record = json.dumps(run(), indent=2) + "\n"
    if args.check:
        assert Path(__file__).with_name("information_projection_records.json").read_text() == record
    else:
        print(record, end="")
