"""Follow held native records and a cold field load through 64 appointments."""

import argparse
from fractions import Fraction
from hashlib import sha256
import json
from pathlib import Path

import numpy as np

from ...observer_atlas.smart_batch.records import digest, radius
from ..coherent_gateway_history import __main__ as coherence
from ..formed_source_work import __main__ as formed
from ..native_field_aperture import __main__ as aperture
from ..ordinary_loop_pickup import __main__ as ordinary
from ..phase_even_work_pickup import __main__ as heat
from ..source_removed_field import __main__ as old

HERE = Path(__file__).parent
OUT = HERE / "records.json"
STOPS = (11, 20, 32, 48, 64)
HORIZON = STOPS[-1]
DT = Fraction(1, 4)
TOL = 3e-12
STATIONS = (265157, 265159)
PHASE_SHOTS = 2**46


def exact_trajectory(gram, source):
    """A_t = -h v_t/(sqrt(3)*32^(t-2)); gram is twice C* C."""
    matrix = (64 * np.eye(gram.shape[0], dtype=int) - gram).astype(object)
    initial = np.zeros(len(source), dtype=object)
    sequence = [initial, initial, source.astype(object)]
    for i in range(2, HORIZON + 1):
        sequence.append(matrix @ sequence[i] - 1024 * sequence[i - 1])
    return sequence


def exact_face(sequence, face, step):
    if step < 2:
        return Fraction(0)
    return -DT * Fraction(int(face @ sequence[step]), 3 * 32 ** (step - 2))


def free_history(gram, source):
    v = np.zeros((HORIZON + 2, len(source)))
    v[2] = -float(DT) * source
    for i in range(2, HORIZON + 1):
        v[i + 1] = 2 * v[i] - v[i - 1] - float(DT**2) * (gram @ v[i])
    return v


def load_reading(boundary, curl, v, drive, pickup, step, polarity):
    h = float(DT)
    before, here, after = polarity * v[step - 1 : step + 2]
    previous_electric = (before - here) / h
    free_electric = (here - after) / h
    midpoint = float(pickup @ (previous_electric + free_electric) / 2)
    loaded_electric = free_electric - midpoint * pickup
    loaded_potential = here - h * loaded_electric
    work = midpoint**2 / 2
    residue = float(
        (loaded_electric @ loaded_electric + (curl @ here) @ (curl @ loaded_potential))
        / 2
    )
    source = -v[2] * polarity / h
    debit = float(source @ source / 2)
    np.testing.assert_allclose(boundary @ loaded_electric, 0, rtol=0, atol=TOL)
    np.testing.assert_allclose(residue + work, debit, rtol=0, atol=TOL)
    return {
        "signed_source_launch": float(drive @ source),
        "source_debit": debit,
        "source_signed_face_flux": float(drive @ here),
        "pickup_signed_face_flux": float(pickup @ here),
        "pickup_incident_midpoint": midpoint,
        "pickup_gain": work,
        "field_residue": residue,
    }


def calibrate_fields(topology, cycles, directions):
    field = old.gateway_field
    boundary, local, spanning, modes, card = ordinary.circuit_carrier(
        topology, cycles, directions
    )
    ring = card["cycle"]
    far = ordinary.range_protocol.opposite_pickup(ring)
    face, vector = ordinary.range_protocol.pickup_mode(local, spanning, ring, far)
    far_mode = np.rint(vector * np.sqrt(3)).astype(int)
    np.testing.assert_array_equal(far_mode @ far_mode, 3)
    pairs, _ = field.paired_modes(topology, cycles, ring, local)
    pair_curl, pair_gram = field.field_action(local, pairs, set(range(len(pairs))))
    actions = {
        "local_triangles": (local, 2 * local.T @ local),
        "adjacent_pairs": (pair_curl, pair_gram),
        "spanning_face": (spanning, 2 * spanning.T @ spanning),
    }
    drive = modes[0] / np.sqrt(3)
    law, probabilities = {}, {}
    for name, (curl, gram) in actions.items():
        courant_bound = DT**2 * int(np.abs(gram).sum(axis=1).max()) / 2
        assert courant_bound < 4
        exact = exact_trajectory(gram, modes[0])
        free = free_history(gram / 2, drive)
        law[name] = {"exact_courant_upper_bound": str(courant_bound), "pickups": {}}
        probabilities[name] = {}
        for side, pickup in (("near", modes[1]), ("far", far_mode)):
            projected = [exact_face(exact, pickup, t) for t in range(HORIZON + 2)]
            midpoints = [
                (projected[t - 1] - projected[t + 1]) / (2 * DT)
                for t in range(1, HORIZON + 1)
            ]
            sample = {}
            probabilities[name][side] = {}
            for n in STOPS:
                probe = pickup / np.sqrt(3)
                midpoint = midpoints[n - 1]
                gain = midpoint**2 / 2
                probabilities[name][side][n] = 2 * gain
                work = {}
                for polarity in (-1, 0, 1):
                    observed = load_reading(
                        boundary, curl, free, drive, probe, n, polarity
                    )
                    np.testing.assert_allclose(
                        [
                            observed["source_signed_face_flux"],
                            observed["pickup_signed_face_flux"],
                            observed["pickup_incident_midpoint"],
                        ],
                        [
                            float(polarity * exact_face(exact, modes[0], n)),
                            float(polarity * projected[n]),
                            float(polarity * midpoint),
                        ],
                        rtol=1e-8,
                        atol=2e-15,
                    )
                    np.testing.assert_allclose(
                        observed["pickup_gain"],
                        float(gain) * polarity**2,
                        rtol=1e-8,
                        atol=2e-24,
                    )
                    work[str(polarity)] = observed
                sample[str(n)] = {
                    "exact_incident_midpoint": str(midpoint),
                    "exact_pickup_work": str(gain),
                    "exact_residue_for_unit_launch": str(Fraction(1, 2) - gain),
                    "signed_books": work,
                }
            law[name]["pickups"][side] = {
                "first_nonzero_pickup_flux": next(
                    (t for t, x in enumerate(projected) if x), None
                ),
                "first_nonzero_incident_midpoint": next(
                    (t for t, x in enumerate(midpoints, 1) if x), None
                ),
                "exact_face_flux_by_step_starting_at_one": [
                    str(x) for x in projected[1 : HORIZON + 1]
                ],
                "exact_incident_midpoint_by_step_starting_at_one": [
                    str(x) for x in midpoints
                ],
                "apertures": sample,
            }
    assert all(
        not p
        for side in probabilities["local_triangles"].values()
        for p in side.values()
    )
    return ring, far, face, law, probabilities


def draws_for(date, port, seed):
    old = np.random.default_rng([seed, date, port])
    first = old.random((coherence.HISTORY, 2, 30, 8))
    cross = old.random((coherence.HISTORY, 8))
    read = old.random((coherence.HISTORY, 2, 12))
    fresh = np.random.default_rng([265171, seed, date, port])
    extra = HORIZON - coherence.HISTORY
    return (
        np.concatenate((first, fresh.random((extra, 2, 30, 8)))),
        np.concatenate((cross, fresh.random((extra, 8)))),
        np.concatenate((read, fresh.random((extra, 2, 12)))),
    )


def live(initial, tags, ports, turns, date, inner, shared):
    within, between = turns
    source, pickup = ports
    stocks = initial.copy()
    words, gateway, receiver, donor = [], [], [], []
    guard = 1.0
    for visit in range(HORIZON):
        if visit:
            order = range(30) if (date - 1 + visit) % 2 == 0 else range(29, -1, -1)
            for end in range(2):
                for j in order:
                    p, q = ordinary.law.LABELLING[j]
                    a, b = tags[end, p], tags[end, q]
                    word, margin = aperture.compare(
                        stocks[end, p], stocks[end, q], inner[visit, end, j], a == b
                    )
                    words.append(word)
                    if end == 0 and source in (p, q):
                        guard = min(guard, margin)
                    stocks[end, p] = within[j, word.bit_count(), a] @ stocks[end, p]
                    stocks[end, q] = within[j, word.bit_count(), b] @ stocks[end, q]
        word, margin = aperture.compare(
            stocks[0, source], stocks[1, pickup], shared[visit]
        )
        guard = min(guard, margin)
        words.append(word)
        gateway.append(word)
        stocks[0, source] = between[word.bit_count()] @ stocks[0, source]
        stocks[1, pickup] = between[word.bit_count()] @ stocks[1, pickup]
        receiver.append(stocks[1].copy())
        donor.append(stocks[0, source].copy())
    return bytes(words), gateway, guard, np.asarray(receiver), donor


def held_native(stock, tags, ports, bases, turns, date, seed, old):
    internal, coupled, clicks = draws_for(date, ports[0], seed)
    initial = stock.copy()
    initial[1, ports[1]] = bases[1][:, 0]
    args = (tags, ports, turns, date, internal, coupled)
    word, gateway, guard, receiver, _ = live(initial, *args)
    first_words = 1 + 61 * (coherence.HISTORY - 1)
    assert sha256(word[:first_words]).hexdigest() == old["packed_comparison_sha256"]
    assert gateway[: coherence.HISTORY] == old["complete_gateway_word"]
    actual_clicks = coherence.terminal_words(receiver, clicks)
    np.testing.assert_array_equal(
        actual_clicks[: coherence.HISTORY], old["ordinary_terminal_words"]
    )
    shadow = coherence.receiver_controls(
        initial[1], tags[1], ports[1], *turns, date, internal[:, 1], gateway
    )
    np.testing.assert_array_equal(shadow, receiver)
    epsilon = min(1 / 64, guard / 4)
    source_rungs = bases[0].conj().T @ initial[0, ports[0]]
    reads = {}
    for signed in (-1, 1):
        replica = initial.copy()
        pulse = source_rungs * np.array([1, 1, np.exp(signed * 1j * epsilon)])
        replica[0, ports[0]] = bases[0] @ pulse
        assert np.linalg.norm(initial[0, ports[0]] - replica[0, ports[0]]) < guard
        np.testing.assert_allclose(
            abs(pulse) ** 2, abs(source_rungs) ** 2, atol=TOL, rtol=0
        )
        fresh_word, fresh_gateway, _, same, donor = live(replica, *args)
        assert fresh_word == word and fresh_gateway == gateway
        np.testing.assert_array_equal(same, receiver)
        panel = {}
        for n in STOPS:
            readings = [
                aperture.phase_probability(basis.conj().T @ ray, 1)[1:]
                for basis, ray in zip(
                    bases, (donor[n - 1], same[n - 1, ports[1]]), strict=True
                )
            ]
            p = np.concatenate(readings) + 0.5
            banks = {}
            for s in STATIONS:
                rng = np.random.default_rng([s, date, seed, signed + 1, n])
                b = rng.binomial(PHASE_SHOTS, np.clip(p, 0, 1))
                np.testing.assert_array_less(
                    abs(b / PHASE_SHOTS - p), radius(PHASE_SHOTS)
                )
                banks[str(s)] = b.tolist()
            panel[str(n)] = {
                "source_pickup_X_Y_probability": np.round(p, 15).tolist(),
                "raw_counts": banks,
            }
        reads[str(signed)] = panel
    return {
        "complete_gateway_word": gateway,
        "all_native_bytes": len(word),
        "native_word_digest": sha256(word).hexdigest(),
        "guard": round(float(guard), 15),
        "pulse_radians": round(float(epsilon), 15),
        "native_live_and_source_removed_terminal_words": actual_clicks.tolist(),
        "live_signed_phase": reads,
    }


def ranges(ring, endpoints):
    graph = ordinary.survey.graph(
        [r["owner"] for r in ring], [tuple(map(tuple, r["gateway"])) for r in ring]
    )
    tree = ordinary.survey.shortest_routes(graph, ordinary.SOURCE)
    result = {}
    for label, endpoint in endpoints.items():
        path = ordinary.survey.path_to(ordinary.SOURCE, endpoint, tree)
        banks = []
        for i, way in enumerate((path, path[::-1])):
            key = ordinary.relay.echo(
                way, np.random.default_rng([265181, i, endpoint[0]])
            )
            marker = ordinary.relay.marker(
                way, np.random.default_rng([265189, i, endpoint[0]])
            )
            banks.append(
                {"authenticated_half_return": key, "material_half_return": marker}
            )
        result[label] = banks
    return result


def paired_work(population, word, measures, near_far, date, seed):
    result = {}
    setup = {
        **measures,
        "ordinary_material": {k: {n: Fraction(0) for n in STOPS} for k in near_far},
    }
    for i, (arm, sides) in enumerate(setup.items()):
        result[arm] = {}
        for j, (side, opportunities) in enumerate(sides.items()):
            result[arm][side] = {}
            for n, probability in opportunities.items():
                books = {}
                for s in STATIONS:
                    for kept in (False, True):
                        rng = np.random.default_rng([s, date, seed, i, j, n, int(kept)])
                        key = (
                            ("source_kept" if kept else "source_removed") + "/" + str(s)
                        )
                        books[key] = aperture.joined_meters(
                            population,
                            probability,
                            near_far[side][word[n - 1].bit_count()],
                            rng,
                            source_available=kept,
                            launch=arm != "ordinary_material",
                        )
                result[arm][side][str(n)] = books
    return result


def acquire():
    topology, archive, cycle, orientation, _, _ = ordinary.closed.enroll()
    ring, far, far_face, field, measures = calibrate_fields(
        topology, cycle, orientation
    )
    endpoints = (ordinary.SOURCE, ordinary.PICKUP)
    indexed_ranges = ranges(ring, {"near": endpoints[1], "far": far})
    owners = topology["enrolled_owners"]
    by_row = {o["row"]: i for i, o in enumerate(owners)}
    indices = [by_row[row] for row, _ in endpoints]
    assert by_row[far[0]] not in ordinary.passive_components(topology)[indices[0]]
    ports = tuple(p for _, p in endpoints)
    tags = np.array(
        [[(owners[i]["sector_word"] >> p) & 1 for p in range(12)] for i in indices]
    )
    assert [t[p] for t, p in zip(tags, ports, strict=True)] == [1, 1]
    refs = [ordinary.chart(owners[i], 1) for i in [*indices, by_row[far[0]]]]
    bases = [basis for basis, _ in refs]
    inner = np.array(
        [
            [[formed.rotation(e, n, tag) for tag in range(2)] for n in range(9)]
            for e in ordinary.law.LABELLING
        ]
    )
    active, _ = heat.contact(topology, by_row, *endpoints)
    shared = [formed.rotation(active, n, 1) for n in range(9)]
    donor_meters = old.turn_meters([bases[0]], shared)
    far_meters = old.turn_meters([bases[2]], [np.eye(3)])[0][0]
    meters = {
        "near": old.turn_meters(bases[:2], shared),
        "far": [[step[0], far_meters] for step in donor_meters],
    }
    history = json.loads(aperture.OUT.read_text())
    for name, previous in (
        ("local_triangles", "local_faces"),
        ("adjacent_pairs", "all_adjacent_pairs"),
        ("spanning_face", "spanning_face"),
    ):
        for side in meters:
            work = field[name]["pickups"][side]["apertures"]["11"]["exact_pickup_work"]
            assert Fraction(work) == Fraction(
                history["field_calibration"][previous][side]["exact_field_readings"][
                    "store_credit"
                ]
            )
    held = {date["date"]: date["books"] for date in history["dates"]}
    panels = []

    def booking(**record):
        if record["lag"]:
            return
        date = record["start"]
        stock = coherence.stock_at_cut(topology, record, indices, tags)
        population = abs(bases[0].conj().T @ stock[0, ports[0]]) ** 2
        both = {}
        for seed, prior in held[date].items():
            native = held_native(
                stock, tags, ports, bases[:2], (inner, shared), date, int(seed), prior
            )
            native["joined_source_loss_pickup_residue"] = paired_work(
                population,
                native["complete_gateway_word"],
                measures,
                meters,
                date,
                int(seed),
            )
            both[seed] = native
        panels.append(
            {
                "date": date,
                "formed_rank_probabilities": np.round(population, 15).tolist(),
                "books": both,
            }
        )

    replay = ordinary.routes.run(
        tuple(n - 1 for n in sorted(held)),
        topology=topology,
        source=archive,
        record_booking=booking,
    )
    return {
        "design_sha256": digest(HERE / "DESIGN.md"),
        "prefix_receipt_sha256": digest(aperture.OUT),
        "archive_comparison_and_terminal_bits": [
            replay["original_distinct_comparison_bits_checked"],
            replay["original_terminal_bits_checked"],
        ],
        "held_apertures": STOPS,
        "far_pickup_face": far_face,
        "pickup_addresses": {"near": endpoints[1], "far": far},
        "independent_ranges": indexed_ranges,
        "reference_clocks": [card for _, card in refs],
        "field_replay": field,
        "phase_meter_axes": ["source_X", "source_Y", "pickup_X", "pickup_Y"],
        "phase_bank_size": PHASE_SHOTS,
        "work_bank_size": aperture.WORK_SHOTS,
        "held_dates": panels,
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    data = json.dumps(acquire(), separators=(",", ":"), allow_nan=False) + "\n"
    if parser.parse_args().write:
        OUT.write_text(data)
    elif OUT.read_text() != data:
        raise SystemExit("The held longer-aperture receipt differs from replay")
    print("Verified the 64-step native schedules and delayed calibrated field work")
