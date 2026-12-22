"""Compare longer keyed ranges and charged X ledgers on the held cell."""

import argparse
from hashlib import sha256
from itertools import combinations
import json
from math import sqrt
from pathlib import Path

import numpy as np

from model.executable_model.carrier import cell

from .....observer_atlas.smart_batch.records import counts, radius
from .....row_20.comparison_green.instrument import lean_labels
from .....row_20.independent_rod.measure import echo, graph, path_to, shortest_routes
from ..dressed_flux.__main__ import geometry
from ..persistent_x_loop.__main__ import PORTS, archive_panels, lab
from ..shared_gauge_link.__main__ import dressed_exchange, exchange, local_turn, ready, tag
from ..x_kinetic_range.__main__ import plain
from ..x_probe_work.__main__ import booked_turn, meter_hold, probe_clock_read


OUT = Path(__file__).with_name("receipt.json")
EARLIER = Path(__file__).parent.parent / "x_radar_impulse" / "receipt.json"
PATHS = ((8, 6, 10, 11), (8, 7, 10, 11))
WITNESS = (8, 11, 9, 6)
SEEDS = (111229, 111239)
OFFERS = 2**22
TOL = 2e-11


def directed_seams(path):
    return list(zip(path[:-1], path[1:], strict=True))


def registered(a, b):
    return lab.law.LABELLING.index(tuple(sorted((a, b))))


def radar(owner):
    """Read every pair in both directions on an independent keyed calendar."""
    neighbors = graph([owner], [])
    ids = [(owner, p) for p in range(12)]
    trees = [shortest_routes(neighbors, address) for address in ids]
    distances = np.zeros((12, 12), dtype=int)
    pairs = {}
    for first, second in combinations(range(12), 2):
        path = path_to(ids[first], ids[second], trees[first])
        distances[first, second] = distances[second, first] = len(path) - 1
        pairs[first, second] = path
    assert np.bincount(distances.ravel()).tolist() == [12, 60, 60, 12]
    stations = []
    for seed in SEEDS:
        rng = np.random.default_rng([seed, 0])
        readings = {}
        for (first, second), path in pairs.items():
            forward, reverse = echo(path, neighbors, rng), echo(path[::-1], neighbors, rng)
            for returned in (forward, reverse):
                assert returned["roundtrip_ticks"] == 2 * distances[first, second]
                assert returned["wrong"] == 0
            readings[f"{first}-{second}"] = [forward, reverse]
        matched = []
        for route in PATHS:
            path = [(owner, address) for address in route]
            for offered in (path, path[::-1]):
                launched = echo(offered, neighbors, rng)
                cut = echo(offered, neighbors, rng, cut=True)
                assert launched["roundtrip_ticks"] == 6 and launched["wrong"] == 0
                assert cut["roundtrip_ticks"] is None and cut["wrong"] == cut["correct"] == 0
                matched.append({"directions": [site[1] for site in offered], "accepted": launched, "cut": cut})
        stations.append({"pairs": readings, "matched_X_routes": matched})
    return distances, {"stations": stations, "shortest_paths": {
        f"{a}-{b}": [p for _, p in path] for (a, b), path in pairs.items()
    }}


def metric_checks(distances):
    """Test whether the measured ranges can be straight Euclidean distances."""
    a, b, c, d = WITNESS
    opposite = distances[a, b] * distances[c, d]
    cross = distances[a, c] * distances[b, d] + distances[a, d] * distances[b, c]
    assert (opposite, cross) == (6, 4)
    squared = distances**2
    stress = squared[a, b] + squared[c, d] - (
        squared[a, c] + squared[a, d] + squared[b, c] + squared[b, d]
    )
    assert stress == 3
    # This is a separate positive control using supplied cell coordinates.
    vectors = lab.law.port_vectors()[0] / 2
    chords = np.linalg.norm(vectors[:, None, :] - vectors[None, :, :], axis=2)
    golden = (1 + sqrt(5)) / 2
    expected = np.array([0, 1, golden, sqrt(1 + golden**2)])
    np.testing.assert_allclose(chords, expected[distances], atol=TOL, rtol=0)
    chord_squared = chords**2
    control = chord_squared[a, b] + chord_squared[c, d] - (
        chord_squared[a, c] + chord_squared[a, d] + chord_squared[b, c] + chord_squared[b, d]
    )
    np.testing.assert_allclose(control, -1, atol=TOL, rtol=0)
    h, j, k = PORTS
    first, second = vectors[j] - vectors[h], vectors[k] - vectors[j]
    tangential = np.array([first, second, np.cross(first, second)])
    supplied = np.linalg.solve(tangential, [[1 / 3, 4 / 3], [1 / 3, 1 / 3], [0, 0]])
    antipodal = (vectors[b] - vectors[a]) @ supplied
    np.testing.assert_allclose(antipodal, [2 / 3, 2], atol=TOL, rtol=0)
    return {
        "witness_ports": WITNESS, "euclidean_squared_distance_stress": int(stress),
        "required_common_relative_error_for_euclidean_fit": (sqrt(6.) - 2.) / (sqrt(6.) + 2.),
        "supplied_chord_squared_distance_stress": float(control),
        "supplied_chord_lengths_by_keyed_range": expected,
        "supplied_antipodal_phase_turns_for_earlier_lifts": antipodal,
    }


def clock_banks(operators):
    """Read the clear and marked clocks on the two same-length archived paths."""
    paths = [[registered(*pair) for pair in directed_seams(path)] for path in PATHS]
    clocks = {}
    for index in sorted({index for path in paths for index in path}):
        byte, turn, generator = operators[index]
        meter_hold(turn, generator)
        blocks = []
        for offset in (0, 3):
            block = slice(offset, offset + 3)
            values, basis = np.linalg.eigh(generator[block, block])
            assert 0 <= values[-1] < np.pi / 2
            np.testing.assert_allclose(values, [-values[-1], 0, values[-1]], atol=TOL, rtol=0)
            blocks.append((byte, turn[block, block], basis, float(values[-1])))
        clocks[index] = blocks
    stations = []
    for seed in SEEDS:
        rng = np.random.default_rng([seed, 1])
        reads = {str(index): [probe_clock_read(rng, clock) for clock in pair] for index, pair in clocks.items()}
        path_bounds = []
        for path in paths:
            path_bounds.append([{
                "clock_radians": sum(reads[str(slot)][sector]["measured_gap"] for slot in path),
                "radius": sum(reads[str(slot)][sector]["gap_radius"] for slot in path),
            } for sector in (0, 1)])
        for a, b in zip(*path_bounds, strict=True):
            assert a["clock_radians"] - a["radius"] > b["clock_radians"] + b["radius"]
        stations.append({"seam_clock_reads_clear_then_marked": reads, "path_readings_clear_then_marked": path_bounds})
    return stations


def conserved_contact_rungs(turn, generator, permutation):
    """Check the separate clear and marked counts through exchange and turn."""
    identity = np.eye(6)
    selected = np.zeros((6, 6, 3))
    selected[:3, 3:, 2] = 1
    address_link = selected.ravel()
    for offset in (0, 3):
        block = slice(offset, offset + 3)
        _, basis = np.linalg.eigh(generator[block, block])
        local = np.zeros((6, 6), dtype=complex)
        local[block, block] = (basis * np.arange(3)) @ basis.conj().T
        np.testing.assert_allclose(turn @ local, local @ turn, atol=TOL, rtol=0)
        summed = np.kron(np.kron(local, identity) + np.kron(identity, local), np.eye(3))
        np.testing.assert_allclose(summed[np.ix_(permutation, permutation)], summed, atol=TOL, rtol=0)
        np.testing.assert_allclose((address_link[:, None] - address_link[None, :]) * summed,
                                   0, atol=TOL, rtol=0)


def carried_records(path, operators, incoming, retained):
    """Continue the actual X branch, retaining a signed link on every crossing."""
    starts = tuple([tag(np.eye(3)[0], port == PORTS[0]) for port in range(12)])
    branches = [(1., starts, PORTS[0], np.eye(3)[0], ())]
    appointments = {registered(a, b): (a, b) for a, b in directed_seams(path)}
    original = min(registered(a, b) for a, b in directed_seams((*PORTS, PORTS[0])))
    permutation = dressed_exchange()
    for index, (first, second) in enumerate(lab.law.LABELLING):
        _, turn, _ = operators[index]
        following = []
        for weight, ports, marked, expected_tag, signs in branches:
            if index == original:
                for frame, port in zip(incoming, PORTS, strict=True):
                    np.testing.assert_allclose(ports[port], tag(frame[:, 0], port == marked), atol=TOL, rtol=0)
            if not retained or index not in appointments:
                updated = list(ports)
                for site in first, second:
                    updated[site] = turn @ updated[site]
                rotor = turn[3:, 3:] @ expected_tag if marked in (first, second) else expected_tag
                following.append((weight, updated, marked, rotor, signs))
                continue
            a, b = appointments[index]
            assert marked == a
            prep = ready(ports[a], ports[b])
            swapped = exchange(prep, permutation)
            for sign in (1, -1):
                offered = (prep + sign * swapped) / 2
                first_out, second_out = ports[b], ports[a]
                next_tag = expected_tag
                if sign < 0:
                    offered = local_turn(offered, turn)
                    first_out, second_out = turn @ first_out, turn @ second_out
                    next_tag = turn[3:, 3:] @ next_tag
                # Select the actual moved charge and its signed +1 path-link
                # reading. Check the complete accepted two-orbital amplitude.
                advanced = offered[:3, 3:, 2]
                branch_probability = float(np.linalg.norm(advanced)**2)
                np.testing.assert_allclose(advanced, sign * np.outer(first_out[:3], second_out[3:]) / 2,
                                           atol=TOL, rtol=0)
                np.testing.assert_allclose(branch_probability, 1 / 4, atol=TOL, rtol=0)
                updated = list(ports)
                updated[a], updated[b] = first_out, second_out
                following.append((weight * branch_probability, updated, b, next_tag, (*signs, sign)))
        branches = following
    terminal = []
    for rate, ports, mark, reference, signs in branches:
        for site, material in enumerate(ports):
            np.testing.assert_allclose(np.linalg.norm(material[3:])**2, int(site == mark), atol=TOL, rtol=0)
        ancestry = float(abs(np.vdot(reference, ports[mark][3:]))**2)
        np.testing.assert_allclose(ancestry, 1, atol=TOL, rtol=0)
        terminal.append((mark, signs, rate))
    if retained:
        assert all(mark == path[-1] and len(signs) == 3 for mark, signs, _ in terminal)
    else:
        assert terminal == [(path[0], (), 1.)]
    return terminal


def field_ledger(path, boundary):
    """Read the static field increment in its stated one-mark normalization."""
    loads = np.eye(12)
    source = loads[path[0]] - 1 / 12
    reference = boundary.T @ np.linalg.solve(boundary @ boundary.T + np.ones((12, 12)) / 12, source)
    current = []
    field = reference.copy()
    energies = []
    for a, b in directed_seams(path):
        seam = registered(a, b)
        move = np.eye(boundary.shape[1])[seam] * (1 if a < b else -1)
        np.testing.assert_allclose(boundary @ move, loads[b] - loads[a], atol=TOL, rtol=0)
        old = field.copy()
        field += move
        np.testing.assert_allclose(boundary @ field, loads[b] - 1 / 12, atol=TOL, rtol=0)
        energies.append(float((old + field) @ move / 2))
        current.append([seam, int(move[seam])])
    np.testing.assert_allclose(sum(energies), (field @ field - reference @ reference) / 2, atol=TOL, rtol=0)
    return {"signed_seams_in_appointment_order": current, "electric_increment_by_appointment": energies,
            "total_electric_increment": sum(energies)}


def route_records(operators, incoming):
    boundary, _, _ = geometry(lean_labels(cell()))
    permutation = dressed_exchange()
    records = []
    for path in PATHS:
        order = [registered(a, b) for a, b in directed_seams(path)]
        assert order == sorted(order)
        for index in order:
            _, turn, generator = operators[index]
            conserved_contact_rungs(turn, generator, permutation)
        ordinary = carried_records(path, operators, incoming, False)
        marked = carried_records(path, operators, incoming, True)
        active_law = [rate for _, _, rate in marked]
        np.testing.assert_allclose(active_law, [1 / 64] * 8, atol=TOL, rtol=0)
        banks = []
        for seed in SEEDS:
            rng = np.random.default_rng([seed, *path])
            law = np.r_[active_law, 1 - sum(active_law)]
            hits = counts(rng, law, OFFERS)
            assert abs(hits[:-1].sum() / OFFERS - 1 / 8) < radius(OFFERS)
            banks.append(hits.tolist())
        records.append({"path": path, "ordinary_terminal_port_sign_word_and_probability": ordinary,
                        "retained_terminal_port_sign_word_and_probability": marked,
                        "field_on_each_retained_arrival": field_ledger(path, boundary),
                        "booked_contact_clear_and_marked_rung_work": [0, 0],
                        "counts_by_qualified_sign_word_then_refusal": banks})
    np.testing.assert_allclose([r["field_on_each_retained_arrival"]["total_electric_increment"] for r in records],
                               5 / 4, atol=TOL, rtol=0)
    return records


def run():
    panels, archive = archive_panels()
    day, _, incoming, _ = panels[0]
    assert day == 1
    source = EARLIER.read_bytes()
    prior = json.loads(source)
    assert prior["archive"] == archive and prior["row"] == lab.ROWS[0]
    document = json.loads(lab.RECEIPT.read_bytes())["capture"]
    bank = np.frombuffer(bytes.fromhex(document["sign1"]), "u1").reshape(2, 33)[0, :30]
    visits = list(enumerate(map(int, bank)))
    operators = [booked_turn(pair, visits) for pair in lab.law.LABELLING]
    distances, ranges = radar(lab.ROWS[0])
    return plain({
        "archive": archive, "earlier_radar_receipt_sha256": sha256(source).hexdigest(), "seeds": SEEDS,
        "held_sweep": day, "booked_internal_bytes_at_X_owner": bytes(bank).hex(),
        "half_return_distances": distances, "echo_reads": ranges, "geometry_comparison": metric_checks(distances),
        "clock_comparison": clock_banks(operators), "sweep_one_X_controls": route_records(operators, incoming),
        "sampled_material_offers_each": OFFERS,
    })


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    result = run()
    if parser.parse_args().write:
        OUT.write_text(json.dumps(result, separators=(",", ":"), allow_nan=False) + "\n")
    elif json.loads(OUT.read_text()) != result:
        raise SystemExit("Held X extended rod comparison differs from its receipt")
    print("Verified the longer X range, clock and field records, and the Euclidean rod obstruction.")


if __name__ == "__main__":
    main()
