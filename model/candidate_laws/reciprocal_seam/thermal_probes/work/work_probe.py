"""Replay a calibrated reversible weight on shared native load records."""

import argparse
from collections import Counter
from functools import cache
from itertools import product
import json
from pathlib import Path

import numpy as np
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import maximum_flow

from ...openwave.row_30.cross_level import level13_rows, level202_rows, require

HERE = Path(__file__).resolve().parent
RUNS = HERE.parents[1] / "runs"
INITIAL_WEIGHT = 2  # The calibration gap is two half-units.
MAX_WEIGHT = 8


def observed(reader):
    def packed(row, slot):
        b = int(row[4 + slot])
        depth = int(row[8 + 2 * slot]) + 256 * int(row[9 + 2 * slot])
        return depth, b >> 4, b & 3, (b >> 2) & 3

    @cache
    def history(owner):
        peers, row = reader(owner)
        require(row[47] == 1, "Uncertified measurement")
        retained = []
        for slot, peer in enumerate(peers):
            depth, outcome, q, p = packed(row, slot)
            peer_ports, peer_row = reader(peer)
            back = peer_ports.index(owner)
            require(
                packed(peer_row, back) == (depth, outcome, p, q),
                "Unmatched contact receipt",
            )
            accepted = bool(
                (int(row[7]) & (1 << slot)) and (int(peer_row[7]) & (1 << back))
            )
            require(accepted == (depth > 0) == (outcome != 3), "Enrollment differs")
            if accepted:
                require(outcome == int({p, q} == {0, 2}), "Unexpected decision")
                retained.append((depth, peer, q, p, outcome))
        retained.sort()
        require(len({e[0] for e in retained}) == len(retained), "Ambiguous local order")
        current = int(row[0])
        for _, _, q, _, outcome in retained:
            require(current == q, "Discontinuous local history")
            if outcome == 1:
                current = 1
        require(current == int(row[1]), "Final reading differs")
        return int(row[0]), current, retained

    return history


def before(history, node, rank):
    initial, final, records = history(node)
    if rank is None:
        return final
    return (
        1
        if any(outcome and depth < rank for depth, _, _, _, outcome in records)
        else initial
    )


def instrument(history, nodes, rank=None):
    # Keep all enrolled bonds incident on the changing stations. External terms
    # are constant across a trial and cancel. Each participant is mutually certified.
    edges = sorted(
        {tuple(sorted((a, b))) for a in nodes for _, b, _, _, _ in history(a)[2]}
    )
    outside = sorted({n for e in edges for n in e} - set(nodes))
    all_nodes = [*nodes, *outside]
    bonds = [(all_nodes.index(a), all_nodes.index(b)) for a, b in edges]
    fixed = tuple(before(history, x, rank) for x in outside)

    def energy(loads, model):
        if model == "site":
            return sum((q - 1) ** 2 for q in loads)
        all_loads = loads + fixed
        return sum({all_loads[a], all_loads[b]} == {0, 2} for a, b in bonds)

    return energy


def step(reading, weight, move, energy, model):
    proposed = list(reading)
    if move == "swap":
        proposed[0], proposed[1] = proposed[1], proposed[0]
    elif move == "repair":
        pair = reading[-2:]
        # The comparison keeps the ordered vacancy and double ports in its receipt.
        if pair == (0, 2):
            proposed[-2:] = (1, 1)
        elif pair == (1, 1):
            proposed[-2:] = (0, 2)
    else:
        raise ValueError(move)
    proposed = tuple(proposed)
    new_weight = weight + energy(reading, model) - energy(proposed, model)
    if 0 <= new_weight <= MAX_WEIGHT:
        return proposed, new_weight
    return reading, weight


def unload(weight, receiver, reserve):
    """Reversibly transfer a gap to a second work load, retaining the initial reserve."""
    if receiver == 0 and weight >= reserve + 2:
        return weight - 2, 1
    if receiver == 1 and reserve <= weight <= MAX_WEIGHT - 2:
        return weight + 2, 0
    return weight, receiver


def trial(reading, moves, energy, model, initial=INITIAL_WEIGHT):
    q, w = reading, initial
    trajectory = [w]
    for move in moves:
        q, w = step(q, w, move, energy, model)
        trajectory.append(w)
    require(
        sum(q) == sum(reading)
        and energy(q, model) + w == energy(reading, model) + initial,
        "Unbalanced weight or load",
    )
    final_q, final_w = q, w
    for move in reversed(moves):
        q, w = step(q, w, move, energy, model)
    require((q, w) == (reading, initial), "Reverse stroke failed")
    remaining, delivered = unload(final_w, 0, initial)
    require(
        remaining + 2 * delivered == final_w
        and unload(remaining, delivered, initial) == (final_w, 0),
        "Secondary work transfer failed",
    )
    return {
        "weight_half_units": trajectory,
        "net_gap_units": (final_w - initial) / 2,
        "final_loads": final_q,
        "secondary_load_excited": delivered,
        "weight_after_secondary_half_units": remaining,
    }


def exhaust(energy, n, moves):
    total = 0
    for model, q, w, move in product(
        ("site", "bond"),
        product(range(3), repeat=n),
        range(MAX_WEIGHT + 1),
        sorted(set(moves)),
    ):
        q1, w1 = step(q, w, move, energy, model)
        require(
            step(q1, w1, move, energy, model) == (q, w),
            "Elementary stroke lost information",
        )
        require(
            sum(q) == sum(q1) and energy(q, model) + w == energy(q1, model) + w1,
            "Elementary stroke lost energy",
        )
        total += 1
    return total


def packing(triples):
    # Split each middle vertex into two joined by a capacity-one arc.
    arcs = set()
    for a, b, c in triples:
        arcs.update(
            [
                ("source", a),
                (a, ("in", b)),
                (("in", b), ("out", b)),
                (("out", b), c),
                (c, "sink"),
            ]
        )
    nodes = list(dict.fromkeys(n for arc in arcs for n in arc))
    idx = {n: i for i, n in enumerate(nodes)}
    rows, cols = zip(*((idx[x], idx[y]) for x, y in arcs))
    capacities = csr_matrix(
        (np.ones(len(rows), dtype=int), (rows, cols)), shape=(len(nodes), len(nodes))
    )
    result = maximum_flow(capacities, idx["source"], idx["sink"])
    return int(result.flow_value)


def panel(reader, center, witness):
    history = observed(reader)
    frontier = sites = {center}
    for _ in range(64):
        frontier = {b for a in frontier for b in reader(a)[0]} - sites
        sites = sites | frontier
    strict, triples = [], []
    direct, direct_contrasts = 0, 0
    for a in sorted(sites):
        _, q, events = history(a)
        peers = {b for _, b, _, _, _ in events if b in sites}
        direct += sum(a < b for b in peers)
        direct_contrasts += sum(a < b and {q, history(b)[1]} == {0, 2} for b in peers)
        for rank, b, aq, bq, outcome in events:
            if a < b and b in sites and outcome:
                vacant, double = (a, b) if aq == 0 else (b, a)
                strict.append((rank, vacant, double))
        if q == 1:
            lo = [b for b in peers if history(b)[1] == 0]
            hi = [b for b in peers if history(b)[1] == 2]
            triples.extend((v, a, d) for v in lo for d in hi)
    require(
        tuple(witness) in triples and direct_contrasts == 0,
        "Witness or native guard changed",
    )
    calibrations, early_hist = {}, Counter()
    for rank, a, b in sorted(strict):
        energy = instrument(history, (a, b), rank)
        require(
            (before(history, a, rank), before(history, b, rank)) == (0, 2),
            "Wrong pre-contact readings",
        )
        pair = {m: trial((0, 2), ("repair",), energy, m) for m in ("site", "bond")}
        change = pair["bond"]["net_gap_units"]
        early_hist[str(change)] += 1
        key = (
            "reference"
            if (a, b) == (11, 10) or (center != 0 and change == 1)
            else "held_out"
        )
        if key == "held_out" and change != 0.5:
            continue
        if (key not in calibrations) or (a, b) == (11, 10):
            calibrations[key] = {
                "local_dependency_rank": rank,
                "vacancy_double": [a, b],
                **pair,
            }
    require(
        calibrations["reference"]["bond"]["net_gap_units"] == 1,
        "Early calibrations differ",
    )
    late_counts = {m: Counter() for m in ("site", "bond")}
    for v, m, d in triples:
        energy = instrument(history, (v, m, d))
        for model in late_counts:
            t = trial((0, 1, 2), ("swap", "repair", "swap"), energy, model)
            require(t["final_loads"] == (1, 1, 1), "Working capital insufficient")
            late_counts[model][str(t["net_gap_units"])] += 1
    energy = instrument(history, tuple(witness))
    measured = history(witness[1])[2]
    late = {
        m: trial((0, 1, 2), ("swap", "repair", "swap"), energy, m)
        for m in ("site", "bond")
    }
    early = calibrations["reference"]
    early_energy = instrument(
        history, early["vacancy_double"], early["local_dependency_rank"]
    )
    held = calibrations["held_out"]
    held_energy = instrument(
        history, held["vacancy_double"], held["local_dependency_rank"]
    )

    def reductions(observable, start, end):
        return [observable(start, m) - observable(end, m) for m in ("site", "bond")]

    baseline = reductions(early_energy, (0, 2), (1, 1))
    held_out = reductions(held_energy, (0, 2), (1, 1))
    routed = reductions(energy, (0, 1, 2), (1, 1, 1))
    require(
        routed == [2 * x - y for x, y in zip(held_out, baseline)],
        "Terminal and reference readout vectors do not satisfy the linear identity",
    )
    checks = exhaust(energy, 3, ("swap", "repair")) + exhaust(
        early_energy, 2, ("repair",)
    )
    return {
        "radius": 64,
        "owners": len(sites),
        "native_direct_seams": direct,
        "terminal_native_direct_contrasts": direct_contrasts,
        "early_native_strict_repairs": len(strict),
        "early_bond_work_gap_units_if_instrumented": dict(sorted(early_hist.items())),
        "early_trials": calibrations,
        "calibration_identity": {
            "coordinates": [
                "vacancies_and_doubles_removed",
                "complementary_enrolled_bonds_removed",
            ],
            "reference": baseline,
            "held_out_direct_repair": held_out,
            "terminal_routed_repair": routed,
            "identity": "terminal = 2 * held_out_direct_repair - reference",
        },
        "terminal_witness_vacancy_middle_double": witness,
        "middle_observer_accepted_contacts_rank_peer_own_peer_strict": measured,
        "terminal_trials": late,
        "sham_no_strokes": {m: trial((0, 1, 2), (), energy, m) for m in late_counts},
        "terminal_without_preloaded_weight": {
            m: trial((0, 1, 2), ("swap", "repair", "swap"), energy, m, 0)
            for m in late_counts
        },
        "individual_terminal_paths": len(triples),
        "terminal_gain_histograms": {m: dict(c) for m, c in late_counts.items()},
        "max_simultaneous_disjoint_recorded_triples": packing(triples),
        "elementary_involution_energy_and_load_checks": checks,
    }


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--level13-shards", type=Path, required=True)
    cli.add_argument("--level13-manifest", type=Path, required=True)
    cli.add_argument("--level202-material", type=Path, required=True)
    cli.add_argument("--verify", action="store_true")
    args = cli.parse_args()
    receipt = json.loads((RUNS / "level202-r3000/level202-central.json").read_text())
    small, shards = level13_rows(
        args.level13_shards,
        args.level13_manifest,
        RUNS.parent.parent / "reciprocal_seam_history/coupled_v2/level13-material-identity.json",
    )
    regional = level202_rows(args.level202_material, receipt)
    center = int(receipt["observer_native_address"]) - int(receipt["key_offset_base"])
    report = {
        "weight_unit": "half of early reference gap",
        "level13": panel(small, 0, [13, 10, 57]),
        "level202": panel(
            lambda a: regional(np.uint64(a)),
            center,
            [1597149488, 1597149464, 1597152292],
        ),
        "level13_shard_sha256": shards,
        "level202_material_sha256": {
            k: receipt["inputs_sha256"][k]
            for k in ("rows.u8", "keys.u64", "core-mask.u8", "neighbors.u32")
        },
    }
    serial = json.dumps(report, indent=2) + "\n"
    if args.verify:
        require(
            serial == (HERE / "results.json").read_text(), "Different work-probe result"
        )
    else:
        print(serial, end="")


if __name__ == "__main__":
    main()
