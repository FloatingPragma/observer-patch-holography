"""Compare complete native repair records across the six orders of a three-seam path."""

import argparse
from fractions import Fraction
import hashlib
from itertools import permutations, product
import json
from pathlib import Path

import sympy as sp

from model.executable_model.carrier import federation
from .replay import DOUBLE, LOADS, PORT_CHARGES, VACANT, charged_write
from .running_clock import certify_lift
from .same_source_epoch import clock_records


PORTS = (0, 1, 82, 83)
SEAMS = {"A": (0, 1), "G": (1, 82), "B": (82, 83)}
LABELS = tuple(SEAMS)
SLOTS = {name: tuple(PORTS.index(p) for p in seam) for name, seam in SEAMS.items()}
ORDERS = tuple(map("".join, permutations(LABELS)))
BASIS = tuple(product(range(len(LOADS)), repeat=len(PORTS)))
RECORDS = Path(__file__).with_name("three_seam_epoch_records.json")

# Keep the quiet collar separate from the four coherent strict-write labels.
BLANK = (-1, 0)
STRICT_WRITES = {
    (a, b): {row: Fraction(str(weight)) for row, weight in charged_write(a, b).items()}
    for a, b in ((DOUBLE, VACANT), (VACANT, DOUBLE))
}


def loads(word):
    return tuple(LOADS[stock] for stock in word)


def ready_edges(occupations):
    return tuple(name for name, (i, j) in SLOTS.items() if abs(occupations[i] - occupations[j]) == 2)


def column(source, order):
    """Exact output amplitudes keyed by terminal stocks and physical collar addresses."""
    result = {(source, (BLANK,) * len(SEAMS)): Fraction(1)}
    for name in order:
        i, j = SLOTS[name]
        address = LABELS.index(name)
        updated = {}
        for (word, collars), weight in result.items():
            write = STRICT_WRITES.get((word[i], word[j]))
            if write is None:
                updated[(word, collars)] = updated.get((word, collars), 0) + weight
                continue
            assert collars[address] == BLANK
            for (coin, contrast, left, right), amplitude in write.items():
                output = list(word)
                output[i], output[j] = left, right
                written = list(collars)
                written[address] = (coin, contrast)
                key = tuple(output), tuple(written)
                updated[key] = updated.get(key, 0) + amplitude * weight
        result = {row: weight for row, weight in updated.items() if weight}
    return result


def greedy(occupations, order):
    ready = ready_edges(occupations)
    accepted = []
    used = set()
    for name in order:
        if name in ready and used.isdisjoint(SEAMS[name]):
            accepted.append(name)
            used.update(SEAMS[name])
    return tuple(name for name in LABELS if name in accepted)


def check_columns(columns, order):
    seen = set()
    writes = [0, 0, 0]
    for source, image in columns.items():
        assert sum(weight**2 for weight in image.values()) == 1
        assert seen.isdisjoint(image)
        seen.update(image)
        initial = loads(source)
        initial_energy = sum(n * n for n in initial)
        charge = sum(PORT_CHARGES[stock] for stock in source)
        accepted = greedy(initial, order)
        matched_ports = {p for name in accepted for p in SEAMS[name]}
        expected_loads = tuple(1 if p in matched_ports else n for p, n in zip(PORTS, initial))
        writes[len(accepted)] += 1
        for word, collars in image:
            recorded = tuple(name for name, c in zip(LABELS, collars) if c != BLANK)
            assert recorded == accepted
            terminal = loads(word)
            assert terminal == expected_loads
            assert sum(terminal) == sum(initial)
            assert sum(PORT_CHARGES[stock] for stock in word) == charge
            assert initial_energy - sum(n * n for n in terminal) == 2 * len(accepted)
            assert not ready_edges(terminal)
    return writes


def tape(source, order, image):
    """Return both the chronological service log and the coherent terminal branch."""
    # The load pattern fixes the flags for a sharp source. The proof of linear
    # equivalence keeps the flags as orthogonal labels for arbitrary sources.
    output, collars = next(iter(image))
    outcomes = {name: "quiet" if c == BLANK else "commit" for name, c in zip(LABELS, collars)}
    return {
        "source_stocks": source,
        "source_loads": loads(source),
        "pre_epoch_request_arrival_order": LABELS,
        "service_log": [
            {"end_time_in_pi_units": slot, "seam": name, "result": outcomes[name]}
            for slot, name in enumerate(order, start=1)
        ],
        "results_by_address": outcomes,
        "terminal_loads": loads(output),
        "coherent_terminal_column": [
            {"stocks": word, "collars_by_address": [None if c == BLANK else c for c in collars],
             "amplitude": str(weight)}
            for (word, collars), weight in sorted(image.items())
        ],
    }


def tape_checksum(columns, order):
    digest = hashlib.sha256()
    for source, image in columns.items():
        payload = json.dumps(tape(source, order, image), separators=(",", ":"), sort_keys=True)
        digest.update(payload.encode() + b"\n")
    return digest.hexdigest()


def double_word(*ports):
    return tuple(DOUBLE if p in ports else VACANT for p in PORTS)


def two_collar_interference(columns):
    """Read both sign quadratures on two successful commits, preserving stocks and coins."""
    orientations = tuple(product((1, -1), repeat=2))
    sources = tuple(double_word(a, b) for a, b in product(SEAMS["A"], SEAMS["B"]))
    outcomes = {}
    for signs in orientations:
        a, b = signs
        amplitudes = {}
        for source, coefficient in zip(sources, (1, b * sp.I, a * sp.I, -a * b)):
            assert columns["ABG"][source] == columns["BAG"][source]
            for row, weight in columns["ABG"][source].items():
                amplitudes[row] = amplitudes.get(row, 0) + coefficient * sp.Rational(weight) / 2
        weights = {}
        for a_read, b_read in orientations:
            groups = {}
            for (word, (left, gateway, right)), amplitude in amplitudes.items():
                a_coin, a_contrast = left
                b_coin, b_contrast = right
                assert gateway == BLANK and abs(a_contrast) == abs(b_contrast) == 2
                a_projection = 1 if a_contrast == 2 else -a_read * sp.I
                b_projection = 1 if b_contrast == 2 else -b_read * sp.I
                key = word, a_coin, b_coin
                groups[key] = groups.get(key, 0) + amplitude * a_projection * b_projection / 2
            probability = sp.simplify(sum(a * sp.conjugate(a) for a in groups.values()))
            assert probability == int((a_read, b_read) == signs)
            weights[f"{a_read:+d},{b_read:+d}"] = str(probability)
        outcomes[f"{a:+d},{b:+d}"] = weights
    return outcomes


def run(include_tapes=False):
    carrier = federation(0)
    assert set(SEAMS.values()) == {edge for edge in carrier.seams if set(edge) <= set(PORTS)}
    assert set(carrier.external).intersection(SEAMS.values()) == {SEAMS["G"]}
    columns = {order: {source: column(source, order) for source in BASIS} for order in ORDERS}
    write_counts = {order: check_columns(cols, order) for order, cols in columns.items()}
    differences = {
        first: {second: sum(columns[first][word] != columns[second][word] for word in BASIS)
                for second in ORDERS}
        for first in ORDERS
    }
    classes = tuple(tuple(o for o in ORDERS if differences[order][o] == 0) for order in ORDERS)
    classes = tuple(dict.fromkeys(classes))
    assert classes == (("AGB",), ("ABG", "BAG"), ("GAB", "GBA"), ("BGA",))
    unsafe = set()
    for source in BASIS:
        matches = all(columns[order][source] == columns[ORDERS[0]][source] for order in ORDERS)
        initial = loads(source)
        ready = ready_edges(initial)
        conflict = any(set(SEAMS[a]).intersection(SEAMS[b]) for a, b in permutations(ready, 2))
        assert matches == (not conflict)
        if conflict:
            unsafe.add(initial)
    safe_count = sum(loads(source) not in unsafe for source in BASIS)
    assert len(unsafe) == 10 and safe_count == 2375

    controls = {}
    for name, source in {
        "ports_0_and_82_doubled": double_word(0, 82),
        "ports_1_and_83_doubled": double_word(1, 83),
        "port_1_doubled": double_word(1),
        "port_82_doubled": double_word(82),
    }.items():
        controls[name] = {o: tape(source, o, columns[o][source]) for o in ORDERS}
    for name, gateway_terminal in {"ports_0_and_82_doubled": (2, 1, 1, 0),
                                  "ports_1_and_83_doubled": (0, 1, 1, 2)}.items():
        outer = controls[name]["ABG"]
        inner = controls[name]["GAB"]
        assert outer["results_by_address"] == {"A": "commit", "G": "quiet", "B": "commit"}
        assert inner["results_by_address"] == {"A": "quiet", "G": "commit", "B": "quiet"}
        assert outer["terminal_loads"] == (1, 1, 1, 1) and inner["terminal_loads"] == gateway_terminal
    single_double_flags = {tuple(tuple(controls[name][o]["results_by_address"].values())
                                 for name in ("port_1_doubled", "port_82_doubled")) for o in ORDERS}
    assert len(single_double_flags) == len(classes)

    result = {
        "ports": PORTS,
        "seams_by_label": SEAMS,
        "collar_address_order": LABELS,
        "collar_index_fields": ("coin", "signed_contrast"),
        "exact_clock_records_all_orders": clock_records(3),
        "hand_lift": certify_lift(),
        "source_basis_column_count": len(BASIS),
        "checked_source_columns_per_number_of_writes": write_counts,
        "address_keyed_order_classes": classes,
        "differing_columns_by_order_pair": differences,
        "all_order_agreement_sharp_load_classes": 3**len(PORTS) - len(unsafe),
        "all_order_agreement_material_columns": safe_count,
        "initial_loads_with_overlapping_ready_seams": sorted(unsafe),
        "coherent_two_collar_phase_weights": two_collar_interference(columns),
        "tape_sha256_by_order": {o: tape_checksum(columns[o], o) for o in ORDERS},
        "full_control_tapes": controls,
    }
    if include_tapes:
        result["all_tapes"] = {o: [tape(source, o, image) for source, image in cols.items()]
                               for o, cols in columns.items()}
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--check", action="store_true", help="compare with the frozen exact receipt")
    mode.add_argument("--tapes", action="store_true", help="print all chronological and coherent column tapes")
    args = parser.parse_args()
    output = json.dumps(run(args.tapes), indent=None if args.tapes else 2, sort_keys=True) + "\n"
    if args.check:
        if output != RECORDS.read_text():
            raise SystemExit(f"Exact replay differs from {RECORDS.name}")
        print(f"Exact replay matches {RECORDS.name}")
    else:
        print(output, end="")


if __name__ == "__main__":
    main()
