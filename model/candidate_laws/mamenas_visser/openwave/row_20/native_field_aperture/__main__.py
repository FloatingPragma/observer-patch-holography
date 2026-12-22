"""Check a native signed boundary aperture with an identical live transcript."""

import argparse
from fractions import Fraction
from hashlib import sha256
import json
from pathlib import Path

import numpy as np

from ...observer_atlas.smart_batch.records import counts, digest, radius
from ..coherent_gateway_history import __main__ as existing
from ..formed_source_work import __main__ as formed
from ..ordinary_loop_pickup import __main__ as ordinary
from ..phase_even_work_pickup import __main__ as heat
from ..source_removed_field import __main__ as source_removed

HERE = Path(__file__).parent
OUT = HERE / "records.json"
STATIONS = (255127, 255131)
PHASE_SHOTS = 2**46
WORK_SHOTS = 2**30
STEP = source_removed.STEP
RESERVE = ordinary.COLD_STORE
BITS = 1 << np.arange(8)
TOL = 2e-12


def rounded(values):
    return np.round(values, 15).tolist()


def compare(left, right, u, same=True):
    square = abs(np.vdot(left, right)) ** 2 if same else 0.0
    probability = float(np.clip((1 - square) / 2, 0, 1))
    return int((u < probability) @ BITS), float(np.min(abs(u - probability)))


def live(initial, tags, ports, internal_turns, gateway_turns, date, internal, external):
    """Keep every signed word while the original product service runs live."""
    current = initial.copy()
    book = []
    gateway_word = []
    pickup_rows = []
    source_at_aperture = None
    margin = 1.0
    source, receiver = ports
    for visit in range(existing.HISTORY):
        if visit:
            order = range(30) if (date - 1 + visit) % 2 == 0 else range(29, -1, -1)
            for owner in range(2):
                for j in order:
                    p, q = ordinary.law.LABELLING[j]
                    u, v = tags[owner, [p, q]]
                    byte, guard = compare(
                        current[owner, p],
                        current[owner, q],
                        internal[visit, owner, j],
                        u == v,
                    )
                    book.append(byte)
                    n = byte.bit_count()
                    current[owner, p] = internal_turns[j, n, u] @ current[owner, p]
                    current[owner, q] = internal_turns[j, n, v] @ current[owner, q]
                    if owner == 0 and source in (p, q):
                        margin = min(margin, guard)
        byte, guard = compare(current[0, source], current[1, receiver], external[visit])
        margin = min(margin, guard)
        n = byte.bit_count()
        book.append(byte)
        gateway_word.append(byte)
        current[0, source] = gateway_turns[n] @ current[0, source]
        current[1, receiver] = gateway_turns[n] @ current[1, receiver]
        pickup_rows.append(current[1].copy())
        if visit + 1 == STEP:
            source_at_aperture = current[0, source].copy()
    assert source_at_aperture is not None
    return (
        bytes(book),
        gateway_word,
        margin,
        np.asarray(pickup_rows),
        source_at_aperture,
    )


def phase_probability(pair, phase_offset):
    interference = pair[0].conj() * pair[2] * phase_offset
    return np.array(
        [abs(pair[0]) ** 2 + abs(pair[2]) ** 2, interference.real, interference.imag]
    )


def native_aperture(stock, tags, ports, bases, turns, date, seed, held):
    rng = np.random.default_rng([seed, date, ports[0]])
    internal = rng.random((existing.HISTORY, 2, 30, 8))
    external = rng.random((existing.HISTORY, 8))
    terminal_draws = rng.random((existing.HISTORY, 2, 12))
    inside, across = turns
    source, pickup = ports
    initial = stock.copy()
    initial[1, pickup] = bases[1][:, 0]
    arguments = (tags, ports, inside, across, date, internal, external)
    words, gateway, margin, terminal, _ = live(initial, *arguments)
    assert gateway == held["live_gateway_word"]
    np.testing.assert_array_equal(
        existing.terminal_words(terminal, terminal_draws),
        held["live_and_transplanted_receiver_words"],
    )
    epsilon = min(1 / 64, margin / 4)
    assert epsilon > 0
    start = bases[0].conj().T @ initial[0, source]
    x = start[0].conj() * start[2]
    offset = x.conj() / abs(x)
    panel = {}
    for sign in (-1, 1):
        arm = initial.copy()
        pulse = start * np.array([1, 1, np.exp(sign * 1j * epsilon)])
        arm[0, source] = bases[0] @ pulse
        assert np.linalg.norm(arm[0, source] - initial[0, source]) < margin
        np.testing.assert_allclose(abs(pulse) ** 2, abs(start) ** 2, atol=TOL, rtol=0)
        changed, altered, _, receiver_rows, source_row = live(arm, *arguments)
        assert changed == words and altered == gateway
        np.testing.assert_array_equal(receiver_rows, terminal)
        at_pickup = bases[1].conj().T @ receiver_rows[STEP - 1, pickup]
        source_read = phase_probability(pulse, offset)
        source_at_aperture = phase_probability(bases[0].conj().T @ source_row, 1)
        receiver_read = phase_probability(at_pickup, 1)
        assert sign * source_read[2] > 0
        panel[str(sign)] = {
            "source_boundary_dial": rounded(source_read),
            "source_boundary_dial_at_pickup": rounded(source_at_aperture),
            "pickup_boundary_dial": rounded(receiver_read),
            "stations": {},
        }
        for station in STATIONS:
            bank = np.random.default_rng([station, date, seed, 1 + sign])
            # Each Ramsey quadrature is read with its own complementary binary analyzer.
            p = np.r_[source_read[1:], receiver_read[1:], source_at_aperture[1:]] + 0.5
            samples = bank.binomial(PHASE_SHOTS, np.clip(p, 0, 1))
            np.testing.assert_array_less(
                abs(samples / PHASE_SHOTS - p), radius(PHASE_SHOTS)
            )
            panel[str(sign)]["stations"][str(station)] = samples.tolist()
    shadow = existing.receiver_controls(
        initial[1], tags[1], pickup, inside, across, date, internal[:, 1], gateway
    )
    np.testing.assert_array_equal(shadow, terminal)
    return {
        "source_touching_comparator_margin": round(margin, 15),
        "pulse_radians": round(epsilon, 15),
        "ordinary_comparison_bytes_matched": len(words),
        "packed_comparison_sha256": sha256(words).hexdigest(),
        "complete_gateway_word": gateway,
        "ordinary_terminal_words": existing.terminal_words(
            terminal, terminal_draws
        ).tolist(),
        "phase_meter_axes": [
            "source_at_entry_X",
            "source_at_entry_Y",
            "pickup_X",
            "pickup_Y",
            "source_at_pickup_X",
            "source_at_pickup_Y",
        ],
        "live_phase_reversal": panel,
    }


def field_books(topology, cycle, signs):
    field = source_removed.gateway_field
    boundary, local, spanning, modes, data = ordinary.circuit_carrier(
        topology, cycle, signs
    )
    ring = data["cycle"]
    far = ordinary.range_protocol.opposite_pickup(ring)
    face, far_vector = ordinary.range_protocol.pickup_mode(local, spanning, ring, far)
    far_mode = np.rint(far_vector * np.sqrt(3)).astype(int)
    pairs, _ = field.paired_modes(topology, cycle, ring, local)
    paired, pair_certificate = field.field_action(local, pairs, set(range(len(pairs))))
    variants = {
        "local_faces": (local, 2 * local.T @ local),
        "all_adjacent_pairs": (paired, pair_certificate),
        "spanning_face": (spanning, 2 * spanning.T @ spanning),
    }
    source = modes[0]
    results = {}
    fractions = {}
    for name, (curl, certificate) in variants.items():
        results[name] = {}
        fractions[name] = {}
        for side, pickup in (("near", modes[1]), ("far", far_mode)):
            readings = field.moments(certificate, source, pickup)
            exact = field.exact_pickup(readings, STEP)
            eta = 2 * exact["store_credit"]
            fractions[name][side] = eta
            panels = {}
            drive = source / np.sqrt(3)
            receiver = pickup / np.sqrt(3)
            for amplitude in (-1, 0, 1):
                potentials, data = source_removed.field_read(
                    boundary, curl, drive, receiver, amplitude, STEP
                )
                source_flux = float(potentials[STEP] @ drive)
                pickup_flux = data["receiver_signed_face_flux_at_load"]
                observed = data["receiver_incident_electric_midpoint_at_load"]
                np.testing.assert_allclose(
                    [pickup_flux, observed],
                    [
                        amplitude * float(exact["signed_face_flux"]),
                        amplitude * float(exact["incident_midpoint"]),
                    ],
                    rtol=1e-8,
                    atol=2e-15,
                )
                np.testing.assert_allclose(
                    data["receiver_store_credit"],
                    amplitude**2 * float(exact["store_credit"]),
                    rtol=1e-8,
                    atol=2e-24,
                )
                panels[str(amplitude)] = {
                    "source_signed_boundary_flux_at_pickup": source_flux,
                    "pickup_signed_boundary_flux_at_pickup": pickup_flux,
                    "pickup_incident_midpoint": observed,
                    "source_debit": data["source_store_debit"],
                    "receiver_gain": data["receiver_store_credit"],
                    "field_residue": data["staggered_field_energy_at_end"],
                }
            assert panels["0"]["source_debit"] == panels["0"]["receiver_gain"] == 0
            results[name][side] = {
                "moments_of_twice_curl_gram": readings,
                "exact_field_readings": {
                    key: str(value) for key, value in exact.items()
                },
                "exact_rung_one_accept_probability": str(eta),
                "exact_field_residue_for_unit_launch": str(
                    Fraction(1, 2) - exact["store_credit"]
                ),
                "field_readings": panels,
            }
    assert not any(fractions["local_faces"].values())
    assert (
        0
        < fractions["all_adjacent_pairs"]["far"]
        < fractions["all_adjacent_pairs"]["near"]
    )
    return ring, far, face, fractions, results


def range_reads(ring, endpoints):
    graph = ordinary.survey.graph(
        [row["owner"] for row in ring],
        [tuple(map(tuple, row["gateway"])) for row in ring],
    )
    tree = ordinary.survey.shortest_routes(graph, ordinary.SOURCE)
    result = {}
    for target, endpoint in endpoints.items():
        path = ordinary.survey.path_to(ordinary.SOURCE, endpoint, tree)
        result[target] = [
            {
                "key": ordinary.relay.echo(
                    route, np.random.default_rng([255157, i, endpoint[0]])
                ),
                "marker": ordinary.relay.marker(
                    route, np.random.default_rng([255159, i, endpoint[0]])
                ),
            }
            for i, route in enumerate((path, path[::-1]))
        ]
    return result


def joined_meters(population, eta, store_tables, rng, *, source_available, launch):
    initial = counts(rng, population if source_available else [1, 0, 0], WORK_SHOTS)
    # The binomial samples the exact rare probability directly. The far paired
    # probability is smaller than a typical categorical rounding grid.
    captured = rng.binomial(int(initial[1]), float(eta))
    residual = int(initial[1]) - captured
    if launch:
        outcomes = (
            (0, 0, 0, 0, initial[0]),
            (1, 0, 1, 0, captured),
            (1, 0, 0, 1, residual),
            (2, 2, 0, 0, initial[2]),
        )
    else:
        outcomes = [(r, r, 0, 0, amount) for r, amount in enumerate(initial)]
    ledgers = np.zeros((2, 3, ordinary.LEVELS), dtype=np.int64)
    joint = np.zeros((3, 3, 3), dtype=np.int64)
    for entry, donor, pickup, field, num in outcomes:
        if not num:
            continue
        recovered = []
        for local, material in enumerate((donor, pickup)):
            draw = counts(rng, store_tables[local][material], int(num))
            final = draw.sum(axis=0)
            (received,) = np.unique(np.argwhere(final).sum(axis=1) - RESERVE)
            recovered.append(int(received))
            ledgers[local] += final
        loss, gain = entry - recovered[0], recovered[1]
        assert loss == gain + field
        joint[loss, gain, field] += num
    assert joint.sum() == WORK_SHOTS
    return {
        "initial_source_rungs": initial.tolist(),
        "independent_source_and_pickup_rung_reserve_histograms": ledgers.tolist(),
        "signed_corrected_loss_gain_residue": joint.tolist(),
        "matched_one_rung_arrivals": int(joint[1, 1, 0]),
    }


def acquire():
    topology, archive, cycle, signs, _, _ = ordinary.closed.enroll()
    ring, far, far_face, fractions, fields = field_books(topology, cycle, signs)
    measured = {
        **fractions,
        "ordinary_material": {"near": Fraction(0), "far": Fraction(0)},
    }
    ranges = range_reads(ring, {"near": ordinary.PICKUP, "far": far})
    owners = topology["enrolled_owners"]
    by_row = {o["row"]: i for i, o in enumerate(owners)}
    endpoints = (ordinary.SOURCE, ordinary.PICKUP)
    indices = [by_row[row] for row, _ in endpoints]
    isolated = ordinary.passive_components(topology)
    assert by_row[far[0]] not in isolated[indices[0]]
    ports = tuple(port for _, port in endpoints)
    tags = np.array(
        [[(owners[i]["sector_word"] >> p) & 1 for p in range(12)] for i in indices]
    )
    assert [t[p] for t, p in zip(tags, ports, strict=True)] == [1, 1]
    refs = [ordinary.chart(owners[i], 1) for i in [*indices, by_row[far[0]]]]
    assert len({card["gap_rad_per_reference_turn"] for _, card in refs}) == 1
    bases = [basis for basis, _ in refs]
    internal = np.array(
        [
            [[formed.rotation(e, n, sector) for sector in range(2)] for n in range(9)]
            for e in ordinary.law.LABELLING
        ]
    )
    edge, _ = heat.contact(topology, by_row, *endpoints)
    across = [formed.rotation(edge, n, 1) for n in range(9)]
    # The last far gateway is a registered identity. The separate marked
    # calorimeter at that address matches the source gap.
    far_edge = next(
        (p, q)
        for a, b, _, _, p, q, enabled in topology["enrolled_links"]
        if (by_row[far[0]], far[1]) in ((a, p), (b, q)) and not enabled
    )
    for n in range(9):
        np.testing.assert_array_equal(formed.rotation(far_edge, n, 1), np.eye(3))
    books = {
        "near": source_removed.turn_meters(bases[:2], across),
        "far": [
            [
                source_removed.turn_meters([bases[0]], [u])[0][0],
                source_removed.turn_meters([bases[2]], [np.eye(3)])[0][0],
            ]
            for u in across
        ],
    }
    previous = json.loads(existing.OUT.read_text())
    held = {
        row["date"]: row["directions"]["forward"]["formed"]["coherent_readouts"]
        for row in previous["held_dates"]
    }
    dated = []

    def booking(**record):
        if record["lag"]:
            return
        date = record["start"]
        stocks = existing.stock_at_cut(topology, record, indices, tags)
        population = abs(bases[0].conj().T @ stocks[0, ports[0]]) ** 2
        result = {}
        for seed, history in held[date].items():
            aperture = native_aperture(
                stocks,
                tags,
                ports,
                bases[:2],
                (internal, across),
                date,
                int(seed),
                history,
            )
            count = aperture["complete_gateway_word"][STEP - 1].bit_count()
            for i, (action, aperture_fractions) in enumerate(measured.items()):
                for j, (side, eta) in enumerate(aperture_fractions.items()):
                    readings = {}
                    for station in STATIONS:
                        for available in (False, True):
                            rng = np.random.default_rng(
                                [station, date, int(seed), i, j, int(available)]
                            )
                            key = (
                                ("kept" if available else "removed")
                                + "/"
                                + str(station)
                            )
                            readings[key] = joined_meters(
                                population,
                                eta,
                                books[side][count],
                                rng,
                                source_available=available,
                                launch=action != "ordinary_material",
                            )
                    aperture.setdefault("field_work_meter", {}).setdefault(action, {})[
                        side
                    ] = readings
            result[seed] = aperture
        dated.append(
            {
                "date": date,
                "observed_source_population_model": rounded(population),
                "books": result,
            }
        )

    replay = ordinary.routes.run(
        tuple(date - 1 for date in sorted(held)),
        topology=topology,
        source=archive,
        record_booking=booking,
    )
    return {
        "design_sha256": digest(HERE / "DESIGN.md"),
        "source_removed_baseline_sha256": digest(source_removed.OUT),
        "coherent_history_baseline_sha256": digest(existing.OUT),
        "certified_archive_bits": [
            replay["original_distinct_comparison_bits_checked"],
            replay["original_terminal_bits_checked"],
        ],
        "addresses": {"source": ordinary.SOURCE, "near": ordinary.PICKUP, "far": far},
        "far_pickup_face": far_face,
        "range_receipts": ranges,
        "matched_rung_timing": [card for _, card in refs],
        "reference_field_aperture": STEP,
        "field_calibration": fields,
        "starts_per_phase_bank": PHASE_SHOTS,
        "starts_per_work_bank": WORK_SHOTS,
        "dates": dated,
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    data = acquire()
    serialized = json.dumps(data, allow_nan=False, separators=(",", ":")) + "\n"
    if parser.parse_args().write:
        OUT.write_text(serialized)
    elif OUT.read_text() != serialized:
        raise SystemExit("The field-aperture receipt differs from replay")
    print("Verified identical live native words and both field aperture distances")
