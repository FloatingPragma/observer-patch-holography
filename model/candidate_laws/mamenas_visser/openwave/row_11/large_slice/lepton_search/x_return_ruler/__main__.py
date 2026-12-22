"""Range the held mark by its own retained first-return records."""

import argparse
from hashlib import sha256
import json
from math import ceil, floor
from pathlib import Path

import numpy as np
from sympy import Matrix, Rational

from model.executable_model.carrier import cell

from .....observer_atlas.smart_batch.records import counts, radius
from .....row_20.comparison_green.instrument import lean_labels
from ..dressed_flux.__main__ import geometry
from ..persistent_x_loop.__main__ import PORTS, archive_panels, lab
from ..shared_gauge_link.__main__ import SHAPE, dressed_exchange, exchange, local_turn, tag
from ..x_extended_rod.__main__ import conserved_contact_rungs, directed_seams, field_ledger, registered
from ..x_kinetic_range.__main__ import plain
from ..x_probe_work.__main__ import booked_turn


OUT = Path(__file__).with_name("receipt.json")
ORBITAL = Path(__file__).parent.parent / "x_orbital_rulers" / "receipt.json"
HOME = 8
TARGETS = (9, 10, 11)
WORK_ROUTES = ((8, 9, 1, 9, 8), (8, 9, 5, 1, 8))
SEEDS = (111317, 111323)
EXCURSIONS = 2**24
WORK_OFFERS = 2**22
MASKS = 2**len(TARGETS)
TOL = 2e-11


def walk_graph():
    neighboring = [[] for _ in range(12)]
    for a, b in lab.law.LABELLING:
        neighboring[a].append(b)
        neighboring[b].append(a)
    assert all(len(sites) == 5 for sites in neighboring)
    return neighboring


def uniform_visit_law(neighboring):
    """Solve a separate absorbing read for a single target visit."""
    solution = []
    for target in TARGETS:
        interior = [site for site in range(12) if site not in (HOME, target)]
        left = Matrix([[5 if i == j else -int(j in neighboring[i]) for j in interior] for i in interior])
        source = Matrix([int(target in neighboring[site]) for site in interior])
        harmonic = dict(zip(interior, left.inv() * source, strict=True)) | {HOME: 0, target: 1}
        solution.append(sum(harmonic[site] for site in neighboring[HOME]) / 5)
    assert solution == [Rational(6, 11), Rational(3, 7), Rational(2, 5)]
    return solution


def landing_mask(port):
    return (1 << TARGETS.index(port)) if port in TARGETS else 0


def arrive(destination, mask, total, states, terminal):
    if destination == HOME:
        terminal[mask] += total
    else:
        states[destination, mask | landing_mask(destination)] += total


def uniform_excursions(rng, neighboring):
    """Keep pooled counts through every retained move to first home return."""
    roster = np.zeros((12, MASKS), dtype=np.int64)
    terminal = np.zeros(MASKS, dtype=np.int64)
    count_by_moves = []
    initial = rng.multinomial(EXCURSIONS, np.full(5, 1 / 5))
    for dest, number in zip(neighboring[HOME], initial, strict=True):
        roster[dest, landing_mask(dest)] += number
    for _ in range(512):
        if not roster.any():
            break
        next_roster = np.zeros_like(roster)
        ended = np.zeros_like(terminal)
        for address, mask in zip(*roster.nonzero(), strict=True):
            out = rng.multinomial(roster[address, mask], np.full(5, 1 / 5))
            for dest, number in zip(neighboring[address], out, strict=True):
                arrive(dest, mask, number, next_roster, ended)
        terminal += ended
        count_by_moves.append(int(ended.sum()))
        roster = next_roster
    assert not roster.any() and terminal.sum() == EXCURSIONS
    return terminal, count_by_moves


def ordered_excursions(rng):
    """Use the same comparator on the alternating forward/reverse booking order."""
    roster = np.zeros((12, MASKS), dtype=np.int64)
    terminal = np.zeros(MASKS, dtype=np.int64)
    waiting = EXCURSIONS
    count_by_sweeps = []
    for sweep in range(512):
        if not waiting and not roster.any():
            break
        order = lab.law.LABELLING if sweep % 2 == 0 else reversed(lab.law.LABELLING)
        ended = np.zeros_like(terminal)
        for a, b in order:
            # Both endpoint transfers use the same pre-appointment occupancy.
            moves_a, moves_b = rng.binomial(roster[a], 0.5), rng.binomial(roster[b], 0.5)
            roster[a] -= moves_a
            roster[b] -= moves_b
            for mask, number in enumerate(moves_a):
                arrive(b, mask, number, roster, ended)
            for mask, number in enumerate(moves_b):
                arrive(a, mask, number, roster, ended)
            if HOME in (a, b):
                departing = int(rng.binomial(waiting, 0.5))
                arrive(b if a == HOME else a, 0, departing, roster, ended)
                waiting -= departing
        count_by_sweeps.append(int(ended.sum()))
        terminal += ended
    assert not waiting and not roster.any() and terminal.sum() == EXCURSIONS
    return terminal, count_by_sweeps


def decode(terminal):
    error = radius(EXCURSIONS)
    probabilities = [sum(terminal[j] for j in range(MASKS) if j & (1 << i)) / EXCURSIONS
                     for i in range(len(TARGETS))]
    assert min(probabilities) > error
    scale = 10**11
    ratios = [[floor(scale * (probabilities[0] - error) / (q + error)) / scale,
               ceil(scale * (probabilities[0] + error) / (q - error)) / scale] for q in probabilities[1:]]
    return {"conditional_return_mask_counts": terminal.tolist(), "visit_probabilities": probabilities,
            "counting_radius": error, "normalized_ruler_intervals": ratios}


def acquire_excursions(neighboring, law, earlier):
    stations = []
    for seed, reference in zip(SEEDS, earlier["stations"], strict=True):
        uniform_rng = np.random.default_rng([seed, 0])
        ordered_rng = np.random.default_rng([seed, 1])
        terminal, moving_steps = uniform_excursions(uniform_rng, neighboring)
        order, sweeps = ordered_excursions(ordered_rng)
        common, archived = decode(terminal), decode(order)
        for probability, exact in zip(common["visit_probabilities"], law, strict=True):
            assert abs(probability - float(exact)) <= common["counting_radius"]
        interval = common["normalized_ruler_intervals"][0]
        assert interval[1] < reference["clear"]["distance_in_8_9_side_units"]["8-10"][0]
        assert interval[0] > reference["marked"]["distance_in_8_9_side_units"]["8-10"][1]
        for port, first, second in zip(TARGETS[1:], common["normalized_ruler_intervals"],
                                        archived["normalized_ruler_intervals"], strict=True):
            clear = reference["clear"]["distance_in_8_9_side_units"][f"8-{port}"]
            marked = reference["marked"]["distance_in_8_9_side_units"][f"8-{port}"]
            assert first[1] < second[0] and clear[0] < second[0] < second[1] < clear[1]
            assert marked[1] < second[0]
        stations.append({"seed": seed, "uniform": common, "alternating_booked_order": archived,
                         "first_return_counts_by_moved_steps_from_2": moving_steps,
                         "ordered_first_return_counts_by_sweep_from_1": sweeps})
    return stations


def initial_stocks(incoming, operators):
    stocks = [tag(np.eye(3)[0], p == HOME) for p in range(12)]
    first_triangle_service = min(registered(a, b) for a, b in directed_seams((*PORTS, PORTS[0])))
    for index in range(first_triangle_service):
        _, turn, _ = operators[index]
        for slot in lab.law.LABELLING[index]:
            stocks[slot] = turn @ stocks[slot]
    for frame, port in zip(incoming, PORTS, strict=True):
        np.testing.assert_allclose(stocks[port], tag(frame[:, 0], port == HOME), atol=TOL, rtol=0)
    return stocks


def four_move_returns(incoming, operators):
    """Read two first returns with the same target mask and movement count."""
    boundary, _, _ = geometry(lean_labels(cell()))
    exchange_index = dressed_exchange()
    original = initial_stocks(incoming, operators)
    records = []
    for route in WORK_ROUTES:
        assert route[0] == route[-1] == HOME and HOME not in route[1:-1]
        mask = sum({landing_mask(p) for p in route})
        assert mask == 1
        branches = [(1., original, original[HOME][3:], ())]
        levels = np.zeros(len(lab.law.LABELLING), dtype=int)
        for a, b in directed_seams(route):
            seam = registered(a, b)
            _, turn, generator = operators[seam]
            conserved_contact_rungs(turn, generator, exchange_index)
            orientation = 1 if a < b else -1
            previous = levels[seam] * orientation
            levels[seam] += orientation
            assert previous + 1 in (0, 1)
            followed = []
            for offer, stocks, mark, signs in branches:
                prep = np.zeros(SHAPE, dtype=complex)
                prep[:, :, previous + 1] = np.outer(stocks[a], stocks[b])
                moved = exchange(prep, exchange_index)
                for sign in (1, -1):
                    selected = (prep + sign * moved) / 2
                    first, second = stocks[b], stocks[a]
                    marked = mark
                    if sign < 0:
                        selected = local_turn(selected, turn)
                        first, second = turn @ first, turn @ second
                        marked = turn[3:, 3:] @ mark
                    arriving = selected[:3, 3:, previous + 2]
                    rate = float(np.linalg.norm(arriving)**2)
                    np.testing.assert_allclose(rate, 1 / 4, atol=TOL, rtol=0)
                    np.testing.assert_allclose(arriving, sign * np.outer(first[:3], second[3:]) / 2,
                                               atol=TOL, rtol=0)
                    updated = list(stocks)
                    updated[a], updated[b] = first, second
                    followed.append((offer * rate, updated, marked, (*signs, sign)))
            branches = followed
        np.testing.assert_array_equal(boundary @ levels, np.zeros(12))
        for rate, stocks, mark, _ in branches:
            np.testing.assert_allclose(abs(np.vdot(mark, stocks[HOME][3:]))**2, 1, atol=TOL, rtol=0)
            np.testing.assert_allclose(rate, 1 / 256, atol=TOL, rtol=0)
        field = field_ledger(route, boundary)
        np.testing.assert_allclose(field["total_electric_increment"], levels @ levels / 2, atol=TOL, rtol=0)
        banks = []
        for seed in SEEDS:
            rng = np.random.default_rng([seed, *route])
            law = [rate for rate, _, _, _ in branches]
            read = counts(rng, np.r_[law, 1 - sum(law)], WORK_OFFERS)
            assert abs(read[:-1].sum() / WORK_OFFERS - 1 / 16) < radius(WORK_OFFERS)
            banks.append(read.tolist())
        records.append({"path": route, "returned_original_X_rate": 1 / 16,
                        "first_return_mask": mask, "moved_steps": len(route) - 1,
                        "clear_and_marked_work_by_local_contact": [0, 0], "signed_field": field,
                        "net_seam_registers": levels, "banks_by_four_parity_signs_then_refusal": banks})
    np.testing.assert_allclose([x["signed_field"]["total_electric_increment"] for x in records], [0, 2],
                               atol=TOL, rtol=0)
    return records


def run():
    panels, archive = archive_panels()
    day, _, incoming, _ = panels[0]
    assert day == 1
    previous = ORBITAL.read_bytes()
    earlier = json.loads(previous)
    assert earlier["archive"] == archive
    source = json.loads(lab.RECEIPT.read_bytes())["capture"]
    posted = np.frombuffer(bytes.fromhex(source["sign1"]), "u1").reshape(2, 33)[0, :30]
    visits = list(enumerate(map(int, posted)))
    operators = [booked_turn(pair, visits) for pair in lab.law.LABELLING]
    graph = walk_graph()
    exact = uniform_visit_law(graph)
    return plain({
        "archive": archive, "earlier_orbital_receipt_sha256": sha256(previous).hexdigest(),
        "source_port": HOME, "targets": TARGETS, "starts_per_excursion_panel": EXCURSIONS,
        "exact_uniform_visit_law": list(map(str, exact)),
        "exact_uniform_normalized_ruler": [str(exact[0] / x) for x in exact],
        "stations": acquire_excursions(graph, exact, earlier),
        "matched_return_work_record_offers_each": WORK_OFFERS,
        "matched_four_move_X_returns": four_move_returns(incoming, operators),
    })


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    result = run()
    if parser.parse_args().write:
        OUT.write_text(json.dumps(result, separators=(",", ":"), allow_nan=False) + "\n")
    elif json.loads(OUT.read_text()) != result:
        raise SystemExit("Held X return ruler and signed work differ from the receipt")
    print("Verified the held X third ruler, booking-order control and same-return field ledger.")


if __name__ == "__main__":
    main()
