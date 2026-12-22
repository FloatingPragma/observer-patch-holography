"""Free-release records for sharp and internally correlated Mamenas-Visser pairs."""
import argparse
from hashlib import sha256
from itertools import combinations, product
import json
from pathlib import Path

import numpy as np

from model.candidate_laws.mamenas_visser import candidate as law
from model.executable_model import cell

HERE = Path(__file__).resolve().parent
RECEIPT = HERE / "results.json"
WAITS = (0, 1, 11, 37, 150, 2_000, 65_536)
SHOTS = 65_536
SEED = 409143
S = np.sqrt(2 / 3)
SWAP = .25


def complete_bank(probabilities, rng):
    p = np.asarray(probabilities, dtype=float)
    if p.min() < -2e-10 or abs(p.sum() - 1) > 2e-10:
        raise ArithmeticError("terminal instrument lost probability")
    clean = np.maximum(0., p.round(11))
    counts = rng.multinomial(SHOTS, clean / clean.sum())
    return {"probabilities": clean.tolist(), "counts": counts.tolist()}


def verify_local_reduction(edges):
    tested = 0
    for edge in edges:
        for oriented in (edge, edge[::-1]):
            for s in (0., S, np.sqrt(2)):
                ops = law.seam_kraus(oriented, s)
                for j, k in enumerate(ops):
                    for bit, p in enumerate(law.SECTORS):
                        if np.linalg.norm(k.conj().T @ p @ k - (j == bit) * p) > 2e-12:
                            raise ArithmeticError("sector pullback changed")
                tested += 1
    # Check the two-site reduction of both channel arms including equal labels.
    for left, right in product(range(2), repeat=2):
        ops = law.seam_kraus(edges[0], S if left != right else 0.)
        start = np.kron(law.SECTORS[left], law.SECTORS[right]) / 9
        for weight in (0., SWAP):
            out = law.exchange_control(ops, start, weight)
            for a, b in product(range(2), repeat=2):
                expected = ((1 - weight) * ((a, b) == (left, right)) +
                            weight * ((a, b) == (right, left)))
                actual = law.probability(out, np.kron(law.SECTORS[a], law.SECTORS[b]))
                if abs(actual - expected) > 2e-12:
                    raise ArithmeticError("joint sector read differs from the exchange reduction")
    return tested


def swap_transition(words, edges):
    index = {w: i for i, w in enumerate(words)}
    matrix = np.zeros((len(words), len(words)))
    for column, w in enumerate(words):
        for a, b in edges:
            dest = tuple(sorted(b if p == a else a if p == b else p for p in w))
            matrix[index[dest], column] += 1
    return (1 - SWAP) * np.eye(len(words)) + SWAP * matrix / len(edges)


def addresses(board, launch, separated, rng):
    words = list(combinations(range(board.n), 2))
    adjacent = np.array([p in board.seams for p in words])
    start = [words.index(launch), words.index(separated)]
    singles = [(i,) for i in range(board.n)]
    t2 = swap_transition(words, board.seams)
    t1 = swap_transition(singles, board.seams)
    panels = []
    for n in WAITS:
        native = np.eye(len(words))
        moved = np.linalg.matrix_power(t2, n)
        single_moved = np.linalg.matrix_power(t1, n)
        arms = {}
        for name, transition in (("registered", native), ("quarter_swap", moved)):
            p = transition[:, start[0]]
            q = transition[:, start[1]]
            adj_per_launch = transition[adjacent].sum(axis=0)
            arms[name] = {
                "all_pairs_address_return_range": np.round([transition.diagonal().min(), transition.diagonal().max()], 10).tolist(),
                "all_30_initial_seams_adjacency_range": np.round([adj_per_launch[adjacent].min(), adj_per_launch[adjacent].max()], 10).tolist(),
                "all_36_initial_nonseams_capture_range": np.round([adj_per_launch[~adjacent].min(), adj_per_launch[~adjacent].max()], 10).tolist(),
                "uniform_start_unconditional_adjacency": round(float(adj_per_launch.mean()), 10),
                "adjacent_launch_terminal": complete_bank(p, rng), "separated_launch_terminal": complete_bank(q, rng),
                "adjacent_launch_original_address": round(float(p[start[0]]), 10),
                "adjacent_launch_any_seam": round(float(p[adjacent].sum()), 10),
                "separated_launch_any_seam": round(float(q[adjacent].sum()), 10),
                "single_constituent_terminal": [complete_bank(
                    (np.eye(board.n) if name == "registered" else single_moved)[:, port], rng) for port in launch],
            }
        panels.append({"local_bookings": n, "arms": arms})
    return {"two_exception_terminal_addresses": [list(w) for w in words], "one_exception_terminal_ports": list(range(board.n)),
            "vacuum_terminal_word": "0" * board.n, "panels": panels}


def joint_turn(edge, launch, *, commutator=True):
    occupied = [p in launch for p in edge]
    u = law.seam_kraus(edge, S if occupied[0] != occupied[1] else 0., commutator=commutator)[1][3:, 3:]
    return np.kron(*(u if port in edge else np.eye(3) for port in launch))


def mismatch_cost(edges, launch, separated, rng):
    stocks = [(), (launch[0],), (launch[1],), (separated[1],), launch, separated]
    measurements = []
    for occupied in stocks:
        banks, estimate, prediction = [], 0., 0.
        for a, b in edges:
            left = law.SECTORS[int(a in occupied)] / 3
            right = law.SECTORS[int(b in occupied)] / 3
            hits = [int(rng.binomial(SHOTS, (1 + law.probability(p, q)) / 2))
                    for p, q in ((left, left), (right, right), (left, right))]
            banks.append(hits)
            estimate += 2 * (hits[0] + hits[1] - 2 * hits[2]) / SHOTS
            prediction += law.mismatch(left, right)
        measurements.append({"occupied": list(occupied), "aa_bb_ab_swap_plus_counts": banks,
                             "sum_from_counts": estimate, "exact_sum": round(prediction, 10)})
    # Each difference uses four independent sums of 30 seams, with weights 2, 2, -4.
    radius = np.sqrt(4 * len(edges) * 24 * np.log(4 / .01) / (2 * SHOTS))
    diffs = []
    for pair_index, other_index in ((4, 2), (5, 3)):
        a, empty, b, c = [measurements[i]["sum_from_counts"] for i in (pair_index, 0, 1, other_index)]
        value = a + empty - b - c
        diffs.append({"pair": list(stocks[pair_index]), "interaction_contrast": value,
                      "interval_joint_99pct": [round(value - radius, 9), round(value + radius, 9)]})
    return {"seam_order": [list(edge) for edge in edges], "stocks": measurements, "pair_minus_singles": diffs}


def sign_bank(joint_purity, rng):
    # The marginal sign means are tr((I/3)^2)=1/3 at each occupied port.
    p = [(1 + (a + b) / 3 + a * b * joint_purity) / 4 for a, b in product((1, -1), repeat=2)]
    bank = complete_bank(p, rng)
    observed = np.asarray(bank["counts"]) / SHOTS
    # ab-a from the locally recorded signs, averaged per original two-copy start.
    return {**bank, "joint_sign_mean": round(float(joint_purity), 10),
            "purity_excess": round(float(joint_purity - 1 / 3), 10),
            "excess_from_draws": round(float(2 * (observed[3] - observed[1])), 10)}


def internal_pair(board, launch, separated, rng):
    pair = np.eye(3).ravel() / np.sqrt(3)
    rho = np.outer(pair, pair)
    edges = [oriented for edge in board.seams for oriented in (edge, edge[::-1])]
    turns = [joint_turn(edge, launch) for edge in edges]
    mean_channel = sum(np.kron(u, u.conj()) for u in turns) / len(turns)
    simpler_turns = [joint_turn(edge, launch, commutator=False) for edge in edges]
    simpler_channel = sum(np.kron(u, u.conj()) for u in simpler_turns) / len(edges)
    untouched = sum(not set(edge).intersection(launch) for edge in edges) / len(edges)
    # Evaluate a literal internal-erasure channel before reducing repeated
    # erasures to the probability that neither occupied port was serviced.
    units = np.eye(3)
    erase = [np.kron(np.outer(i, j) / np.sqrt(3), np.eye(3)) for i in units for j in units]
    incident = next(edge for edge in edges if launch[0] in edge and launch[1] not in edge)
    turned = joint_turn(incident, launch)
    erased = law.channel(erase, turned @ rho @ turned.conj().T)
    if np.linalg.norm(erased - np.eye(9) / 9) > 2e-12:
        raise ArithmeticError("internal erasure differs from the two-port control reduction")
    rows = []
    for n in WAITS:
        state = (np.linalg.matrix_power(mean_channel, n) @ rho.ravel()).reshape(rho.shape)
        simpler = (np.linalg.matrix_power(simpler_channel, n) @ rho.ravel()).reshape(rho.shape)
        if abs(state.trace() - 1) > 2e-10 or np.linalg.eigvalsh(state).min() < -2e-10:
            raise ArithmeticError("averaged two-port quantum channel failed the density check")
        axes = np.diag(state).real
        rows.append({
            "local_bookings": n, "fixed_axis_equal_label": round(float(axes[[0, 4, 8]].sum()), 10),
            "fixed_axis_equal_without_commutator": round(float(simpler.diagonal().real[[0, 4, 8]].sum()), 10),
            "fixed_axis_joint_tags_00_through_22": complete_bank(axes, rng),
            "same_bookings": sign_bank(1., rng),
            "independent_bookings": sign_bank(float(np.vdot(state, state).real), rng),
            "sector_preserving_internal_erasure": sign_bank(untouched**n + (1 - untouched**n) / 9, rng),
        })
    # Execute two specific, different bookings histories as a check on the
    # pathwise unitary proof, also at a graph-distance-three launch.
    literal = []
    for ports in (launch, separated):
        histories = []
        for history_seed in (491, 497):
            choices = np.random.default_rng(history_seed).integers(len(edges), size=150)
            out = pair.astype(complex)
            for idx in choices:
                out = joint_turn(edges[idx], ports) @ out
            histories.append(out)
        one, two = histories
        literal.append({"ports": list(ports), "history_seeds": [491, 497], "bookings": len(choices),
                        "same_history_purity": round(float(abs(np.vdot(one, one))**2), 10),
                        "different_history_overlap": round(float(abs(np.vdot(one, two))**2), 10),
                        "one_port_purity": round(float(np.linalg.norm(one.reshape(3, 3) @ one.reshape(3, 3).conj().T)**2), 10)})
    banks = len(WAITS) * 3 + 2
    radius = 4 * np.sqrt(np.log(2 * banks / .01) / (2 * SHOTS))
    return {"sign_order": ["++", "+-", "-+", "--"], "panels": rows,
            "excess_sampling_radius_joint_99pct": round(float(radius), 10),
            "classically_correlated_same_bookings": sign_bank(1 / 3, rng),
            "independent_same_bookings": sign_bank(1 / 9, rng),
            "literal_histories": literal}


def run():
    board = cell()
    launch = tuple(board.seams[0])
    neighbours = board.neighbours
    separated = next((launch[0], p) for p in range(board.n) if p != launch[0] and
                     p not in neighbours[launch[0]] and not set(neighbours[p]).intersection(neighbours[launch[0]]))
    checks = verify_local_reduction(board.seams)
    rng = np.random.default_rng(SEED)
    return {"schema": "oph.n4_register.row_04.v1", "candidate": law.NAME,
            "law_sha256": sha256(Path(law.__file__).read_bytes()).hexdigest(),
            "ports": board.n, "seams": len(board.seams), "adjacent_launch": list(launch),
            "separated_launch": list(separated), "local_kraus_checks": checks,
            "seed": SEED, "draws_per_bank": SHOTS, "direct_source_acceptance": 1,
            "address_release": addresses(board, launch, separated, rng),
            "two_copy_release": internal_pair(board, launch, separated, rng),
            "mismatch_cost": mismatch_cost(board.seams, launch, separated, rng)}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--write", action="store_true")
    mode.add_argument("--check", action="store_true")
    args = parser.parse_args()
    text = json.dumps(run(), indent=2, allow_nan=False) + "\n"
    if args.write:
        RECEIPT.write_text(text)
    elif args.check:
        if RECEIPT.read_text() != text:
            raise SystemExit("the stable-pair replay differs from results.json")
        print("The Mamenas-Visser free-release records match.")
    else:
        print(text, end="")


if __name__ == "__main__":
    main()
