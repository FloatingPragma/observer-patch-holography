"""Two marked spectator readers after the enrolled native shared comparison."""

import argparse
from hashlib import sha256
import json
from math import comb, log, sqrt
from pathlib import Path

import numpy as np

from model.candidate_laws.mamenas_visser import candidate as law
from model.experiments.mamenas_visser_formation import dynamic_slice as sim
from model.experiments.mamenas_visser_formation.lss202_records import (
    RecordArchive,
    open_source,
)

from .shortlist_held_arrivals import get_topology, read_range
from .singleton_roles import DRAW, HERE, first_internal


ROWS = (6396870, 6396871)
PORTS = (8, 10)
SPECTATORS = (2, 6)  # First two marked nongateway ports adjacent to peer port 10.
RECEIPT = HERE / "shared-spectators.json"


def extract(location, enrollment, census):
    with open_source(location) as stream:
        archive = RecordArchive(stream)
        if (
            archive.metadata["topology_digest"] != enrollment["topology_digest"]
            or archive.metadata["records_sha256"]["words"]
            != enrollment["initial_words_sha256"]
            or archive.owner_count != census["core_owners"]
        ):
            raise ValueError("Different run or topology")
        etag = getattr(getattr(stream, "raw", None), "etag", None)
        if etag and etag != census["etag"]:
            raise ValueError("Changed S3 object version")
        records = {}
        for name, field, width, sweep in (
            ("owners", "owner_bytes", 52, 0),
            ("words", "words", 2, 0),
            ("sign1", "sign_banks", 33, 0),
            ("click1", "click_words", 4, 0),
            ("sign2", "sign_banks", 33, 1),
            ("click2", "click_words", 4, 1),
            ("sign1000", "sign_banks", 33, 999),
            ("click1000", "click_words", 4, 999),
            ("click213", "click_words", 4, 212),
            ("click245", "click_words", 4, 244),
        ):
            offset = archive.offsets[field] + width * (
                sweep * archive.owner_count + ROWS[0]
            )
            records[name] = read_range(stream, offset, 2 * width).hex()
        return records


def second_internal(stocks, words, owners):
    sectors = words[:, None] >> np.arange(12) & 1
    stocks = stocks.copy()
    banks = np.zeros((2, 30), dtype=np.uint8)
    for seam in reversed(range(30)):
        p, q = law.LABELLING[seam]
        overlap = (stocks[:, p].conj() * stocks[:, q]).sum(axis=1) * (
            sectors[:, p] == sectors[:, q]
        )
        signs = (
            DRAW(1, sim.INTERNAL, seam, owners, 8)
            < ((1 - abs(overlap) ** 2) / 2)[:, None]
        )
        banks[:, seam] = np.packbits(signs, axis=1, bitorder="little")[:, 0]
        for i, n in enumerate(signs.sum(axis=1)):
            for port in (p, q):
                k = 3 * sectors[i, port]
                stocks[i, port] = (
                    sim.rotation(p, q, int(n))[k : k + 3, k : k + 3].real
                    @ stocks[i, port]
                )
    return stocks, banks


def turn_gateway(stocks, count):
    after = stocks.copy()
    r = sim.rotation(*PORTS, count)[3:, 3:].real
    for i, p in enumerate(PORTS):
        after[i, p] = r @ stocks[i, p]
    return after


def measure(topology, capture, enrollment):
    previous = json.loads((HERE / "singleton-roles.json").read_bytes())[
        "best_shuffling_control_with_two_clear_receivers"
    ]
    if tuple(previous["reported_rows"]) != ROWS:
        raise ValueError("Selected gateway differs from previous intervention")
    data = {k: bytes.fromhex(v) for k, v in capture.items()}
    owners = tuple(
        int.from_bytes(data["owners"][52 * i : 52 * i + 52], "big") for i in range(2)
    )
    assert owners == (int(previous["owner"]), int(previous["peer"]))
    top = get_topology(topology, enrollment["topology_digest"])
    core = np.flatnonzero(top.distance <= 2582)
    nodes = core[list(ROWS)]
    for i, node in enumerate(nodes):
        address = int(top.meta["address_base"]) + int.from_bytes(
            top.address_suffixes[node].tobytes(), "big"
        )
        assert address == owners[i]
        for slot, port in enumerate(top.ports[node]):
            peer = top.neighbors[node, slot]
            q = int(top.ports[peer, top.reverse_slots[node, slot]])
            if port == PORTS[i]:
                assert peer == nodes[1 - i] and q == PORTS[1 - i] and slot == 1
            else:
                for n in range(9):
                    np.testing.assert_array_equal(
                        sim.rotation(int(port), q, n), np.eye(6)
                    )
    words, first_banks, frames = first_internal(owners)
    np.testing.assert_array_equal(words, np.frombuffer(data["words"], dtype="<u2"))
    marked = [p for p in range(12) if words[1] & (1 << p)]
    adjacent = [
        p
        for p in marked
        if (min(p, PORTS[1]), max(p, PORTS[1])) in law.LABELLING
        and p not in top.ports[nodes[1]]
    ]
    assert tuple(adjacent[:2]) == SPECTATORS
    signs = [
        np.frombuffer(data[k], dtype=np.uint8).reshape(2, 33)
        for k in ("sign1", "sign2")
    ]
    np.testing.assert_array_equal(first_banks, signs[0][:, :30])
    stocks = frames[:, :, :, 0]
    peer = stocks[1, PORTS[1]]
    source = frames[0, PORTS[0]]
    p_minus = np.clip((1 - (peer @ source) ** 2) / 2, 0, 1)
    np.testing.assert_allclose(
        p_minus, previous["shared_sign_probabilities"], atol=1e-12, rtol=0
    )
    # Reproduce both native shared bytes, both sets of 30 internal bookings
    # and both owners' full two-reader words through the two dated sweeps.
    native = stocks.copy()
    counts = []
    for sweep, raw in enumerate(signs):
        if sweep == 1:
            native, banks = second_internal(native, words, owners)
            np.testing.assert_array_equal(banks, raw[:, :30])
        overlap = native[0, PORTS[0]] @ native[1, PORTS[1]]
        darts = DRAW(sweep, sim.EXTERNAL, 1, (owners[0],), 8)[0]
        negative = darts < (1 - overlap**2) / 2
        byte = int(np.packbits(negative, bitorder="little")[0])
        np.testing.assert_array_equal(raw[:, 31], [byte, byte])
        counts.append(byte.bit_count())
        native = turn_gateway(native, byte.bit_count())
        chances = np.clip(1 - native[:, :, 0] ** 2, 0, 1)
        reader = (
            DRAW(sweep, sim.READER, 0, owners, 24).reshape(2, 2, 12)
            < chances[:, None, :]
        )
        booked = np.frombuffer(data[f"click{sweep + 1}"], dtype="<u2").reshape(2, 2)
        np.testing.assert_array_equal(reader @ (1 << np.arange(12)), booked)

    # The donor tag is read after the first contact. Both remote spectator
    # clicks are read at sweep two. No further external turn acts at either.
    bins = np.arange(9)
    law_by_n = np.array(
        [comb(8, n) * p_minus**n * (1 - p_minus) ** (8 - n) for n in bins]
    )
    local_by_n = []
    remote_by_n = []
    error_overlap = 0.0
    for count in bins:
        r = sim.rotation(*PORTS, int(count))[3:, 3:].real
        local_by_n.append((r @ source) ** 2)
        error_overlap = max(
            error_overlap, np.max(abs((r @ peer) @ (r @ source) - peer @ source))
        )
        after, _ = second_internal(turn_gateway(stocks, int(count)), words, owners)
        remote_by_n.append(1 - after[1, SPECTATORS, 0] ** 2)
    local_by_n = np.array(local_by_n)
    remote_by_n = np.array(remote_by_n)
    assert np.all(remote_by_n > 0) and np.all(remote_by_n < 1)
    assert np.all(local_by_n > 0) and error_overlap < 1e-12
    both = remote_by_n.prod(axis=1)
    joint = np.einsum("ni,noi,n->oi", law_by_n, local_by_n, both)
    separated = law_by_n.T @ remote_by_n
    np.testing.assert_allclose(joint.sum(axis=0), law_by_n.T @ both, rtol=0, atol=1e-12)
    # A second native clock dial uses the (positive) fixed-axis complement
    # of the actual one-negative gateway turn as the excitation space.
    fixed_turn = sim.rotation(*PORTS, 1)[3:, 3:].real
    axis = np.linalg.svd(fixed_turn - np.eye(3))[2][-1]
    clock_gap = np.arccos(np.clip((np.trace(fixed_turn) - 1) / 2, -1, 1))
    spectral_motion = []
    for n in bins:
        r = sim.rotation(*PORTS, int(n))[3:, 3:].real
        # Different bank counts have different turn axes; use that booking's
        # own phase ruler for an exact before/after commuting read.
        v = np.linalg.svd(r - np.eye(3))[2][-1] if n else axis
        dial = np.eye(3) - np.outer(v, v)
        spectral_motion.append(float(np.max(abs(r.T @ dial @ r - dial))))

    # Two independent stations repeat the calibrated instrument. Grouped
    # binomial/multinomial draws give the exact repeated-record law.
    starts = 2**23
    station_rows = []
    for seed in (6396870, 6396871):
        rng = np.random.default_rng(seed)
        readings = []
        for i in range(3):
            probabilities = np.r_[joint[:, i], 1 - joint[:, i].sum()]
            readings.append(rng.multinomial(starts, probabilities).tolist())
        station_rows.append(readings)
    half_width = sqrt(log(2 * 2 * 3 * 4 / 0.01) / (2 * starts))
    return {
        "owner_rows": list(ROWS),
        "gateway_ports": list(PORTS),
        "receiver_spectators": list(SPECTATORS),
        "capture_sha256": sha256(
            b"".join(
                data[k]
                for k in (
                    "owners",
                    "words",
                    "sign1",
                    "click1",
                    "sign2",
                    "click2",
                    "sign1000",
                    "click1000",
                    "click213",
                    "click245",
                )
            )
        ).hexdigest(),
        "original_gateway_minus_counts": counts,
        "native_internal_bytes_verified": 120,
        "native_shared_gateway_bytes_verified": 4,
        "native_terminal_reader_bits_verified": 96,
        "sign_probabilities": p_minus.tolist(),
        "spectator_clicks_given_shared_negative_count": remote_by_n.tolist(),
        "spectator_clicks_by_launch": separated.tolist(),
        "both_spectators_by_launch": (law_by_n.T @ both).tolist(),
        "donor_out_by_in_and_both_spectators": joint.tolist(),
        "minimum_terminal_probability_across_81_bank_input_output_combinations": float(
            local_by_n.min()
        ),
        "parked_first_gateway_spectator_clicks_all_launches": remote_by_n[0].tolist(),
        "maximum_overlap_change_at_first_common_turn": float(error_overlap),
        "one_negative_clock_gap_rad": float(clock_gap),
        "maximum_booked_ruler_change_at_first_common_turn": max(spectral_motion),
        "station_counts_by_input_for_daughters_0_1_2_plus_other": station_rows,
        "station_starts_per_input": starts,
        "simultaneous_99_probability_margin": half_width,
        "marked_spectator_flight": long_flight(frames, words, owners, capture),
        "prepared_common_clock_rungs": common_rungs(stocks, words, owners),
    }


def common_rungs(stocks, words, owners):
    """Calibrate a signed common phase ruler and read three coincident rung changes."""
    turn = sim.rotation(*PORTS, 1)[3:, 3:].real
    values, basis = np.linalg.eig(turn)
    order = np.argsort(np.angle(values))
    values, basis = values[order], basis[:, order]
    np.testing.assert_allclose(basis.conj().T @ basis, np.eye(3), atol=1e-13)
    phases = np.angle(values)
    np.testing.assert_allclose(phases, [-phases[2], 0, phases[2]], atol=1e-13)
    prep = stocks.astype(complex)
    prep[0, PORTS[0]] = basis[:, 2]  # Upper charged line.
    prep[1, SPECTATORS] = basis[:, 0]  # Two independently enrolled lower lines.
    p_minus = (1 - abs(np.vdot(prep[0, PORTS[0]], prep[1, PORTS[1]])) ** 2) / 2
    weights = np.array(
        [comb(8, n) * p_minus**n * (1 - p_minus) ** (8 - n) for n in range(9)]
    )
    by_count = []
    for n in range(9):
        out, _ = second_internal(turn_gateway(prep, n), words, owners)
        charged = abs(basis.conj().T @ out[0, PORTS[0]]) ** 2
        # Middle is one gap above each independently registered lower line.
        two_rises = np.prod(abs(out[1, SPECTATORS] @ basis[:, 1].conj()) ** 2)
        by_count.append(charged * two_rises)
    by_count = np.array(by_count)
    arms = {
        "active_first_gateway": weights @ by_count,
        "parked_first_gateway": by_count[0],
        "all_turns_parked": np.zeros(3),
    }
    repeats = 2**29
    stations = []
    for seed in (920213, 920245):
        rng = np.random.default_rng(seed)
        readings = {}
        for arm, probs in arms.items():
            readings[arm] = rng.multinomial(
                repeats, np.r_[probs, 1 - probs.sum()]
            ).tolist()
        # Independently read the commanded phase on each of the three tagged specimens.
        quadratures = []
        for v in values:
            qr = (
                2 * rng.binomial(repeats, (1 + np.clip(v.real, -1, 1)) / 2) / repeats
                - 1
            )
            qi = (
                2 * rng.binomial(repeats, (1 + np.clip(v.imag, -1, 1)) / 2) / repeats
                - 1
            )
            quadratures.append(float(np.arctan2(qi, qr)))
        stations.append(
            {"phase_readings_radians": quadratures, "rung_counts_by_arm": readings}
        )
    return {
        "rung_phases_rad": phases.tolist(),
        "first_gateway_minus_probability": float(p_minus),
        "daughter_lower_middle_upper_and_two_middle_products": {
            k: v.tolist() for k, v in arms.items()
        },
        "fresh_starts_per_station_arm": repeats,
        "stations": stations,
    }


def long_flight(frames, words, owners, capture):
    """Use the same addressed tapes in three operating and three parked launches."""
    arm_count = 6
    tags = np.tile(np.arange(3), 2)
    stored = np.broadcast_to(frames[:, :, :, 0], (arm_count, 2, 12, 3)).copy()
    stored[:, 0, PORTS[0], :] = frames[0, PORTS[0]][:, tags].T
    turns = np.array(
        [
            [sim.rotation(p, q, n).real for n in range(9)]
            for p, q in (*law.LABELLING, PORTS)
        ]
    )
    sectors = words[:, None] >> np.arange(12) & 1
    blocks = np.stack((turns[:, :, :3, :3], turns[:, :, 3:, 3:]), axis=1)
    same = np.array([sectors[:, p] == sectors[:, q] for p, q in law.LABELLING])
    pair_rates = np.empty((1000, 3))
    pair_bits = np.empty((1000, 3, 2), dtype=bool)
    first_double = [None, None]
    snapshots = {}
    for sweep in range(1000):
        if sweep:
            order = range(30) if sweep % 2 == 0 else reversed(range(30))
            for seam in order:
                p, q = law.LABELLING[seam]
                overlaps = (
                    np.sum(stored[:, :, p] * stored[:, :, q], axis=2) * same[seam]
                )
                draws = DRAW(sweep, sim.INTERNAL, seam, owners, 8)
                negative = draws[None, :, :] < ((1 - overlaps**2) / 2)[:, :, None]
                n = negative.sum(axis=2)
                for port in (p, q):
                    move = blocks[seam, sectors[:, port][None, :], n]
                    stored[:, :, port] = np.einsum(
                        "abij,abj->abi", move, stored[:, :, port]
                    )
        overlaps = np.sum(stored[:, 0, PORTS[0]] * stored[:, 1, PORTS[1]], axis=1)
        darts = DRAW(sweep, sim.EXTERNAL, 1, (owners[0],), 8)
        negative = darts < ((1 - overlaps**2) / 2)[:, None]
        count = negative.sum(axis=1)
        count[3:] = 0
        for i, p in enumerate(PORTS):
            stored[:, i, p] = np.einsum(
                "aij,aj->ai", blocks[30, 1, count], stored[:, i, p]
            )
        chances = np.clip(1 - stored[:, :, :, 0] ** 2, 0, 1)
        np.testing.assert_array_equal(
            chances[3:, 1], np.broadcast_to(chances[3, 1], (3, 12))
        )
        reader = DRAW(sweep, sim.READER, 0, owners, 24).reshape(2, 2, 12)
        bits = reader[None, :, :, :] < chances[:, :, None, :]
        pair_rates[sweep] = chances[:3, 1][:, SPECTATORS].prod(axis=1)
        pair_bits[sweep] = np.all(bits[:3, 1][:, :, SPECTATORS], axis=2)
        for i in (1, 2):
            if (
                first_double[i - 1] is None
                and not np.any(bits[0, 1][:, SPECTATORS])
                and np.all(bits[i, 1][:, SPECTATORS])
            ):
                first_double[i - 1] = sweep + 1
        if sweep in (0, 1, 212, 244, 999):
            snapshots[str(sweep + 1)] = {
                "native_click_words": (bits[0] @ (1 << np.arange(12))).tolist(),
                "native_shared_byte": int(
                    np.packbits(negative[0], bitorder="little")[0]
                ),
            }
    for k in (1, 2, 213, 245, 1000):
        expected = np.frombuffer(
            bytes.fromhex(capture[f"click{k}"]), dtype="<u2"
        ).reshape(2, 2)
        np.testing.assert_array_equal(snapshots[str(k)]["native_click_words"], expected)
        if f"sign{k}" in capture:
            banks = np.frombuffer(
                bytes.fromhex(capture[f"sign{k}"]), dtype=np.uint8
            ).reshape(2, 33)
            np.testing.assert_array_equal(
                banks[:, 31], [snapshots[str(k)]["native_shared_byte"]] * 2
            )
    cuts = []
    # For every late date and pair of tags fix the direction from the
    # repair records before checking either independent terminal reader.
    lo = slice(500, 1000)
    for i, j in ((0, 1), (0, 2), (1, 2)):
        forecast = np.sign(pair_rates[lo, i] - pair_rates[lo, j])
        observed = pair_bits[lo, i].astype(int) - pair_bits[lo, j]
        contrasts = (forecast[:, None] * observed).mean(axis=0)
        cuts.append(
            {
                "launches": [i, j],
                "predicted_mean_absolute_pair_contrast": float(
                    abs(pair_rates[lo, i] - pair_rates[lo, j]).mean()
                ),
                "held_reader_A_B": contrasts.tolist(),
            }
        )
    # Enrol three late appointments using only the comparison-tape predictions.
    # At each enrol the largest own-tag probability advantage over BOTH others.
    held_rates = pair_rates[lo]
    dates = [
        int(
            np.argmax(
                held_rates[:, i] - np.max(np.delete(held_rates, i, axis=1), axis=1)
            )
        )
        for i in range(3)
    ]
    assert len(set(dates)) == 3
    response = held_rates[dates]
    repeats = 2**18
    entry_error = sqrt(log(2 * 18 / 0.01) / (2 * repeats))
    laboratories = []
    for seed in (6396213, 6396245):
        fresh = np.random.default_rng(seed).binomial(repeats, response)
        least = np.linalg.svd(fresh / repeats, compute_uv=False)[-1]
        laboratories.append(
            {
                "click_counts": fresh.tolist(),
                "least_singular_value_99_lower": float(least - 3 * entry_error),
            }
        )
    return {
        "stopped_pair_response_rank": {
            "sweeps": [501 + t for t in dates],
            "starts_per_cell_per_lab": repeats,
            "predicted_pair_response": response.tolist(),
            "per_entry_simultaneous_99_error": entry_error,
            "laboratories": laboratories,
        },
        "first_two_station_double_click_against_four_native_zeros_for_tags_1_2": first_double,
        "snapshots_verified": snapshots,
        "number_of_held_clock_appointments": 500,
        "matched_pair_discrimination": cuts,
        "simultaneous_99_margin_per_reader": 2 * sqrt(log(2 * 6 / 0.01) / (2 * 500)),
        "number_of_parked_dates_with_any_different_peer_rate": 0,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("topology", type=Path)
    parser.add_argument(
        "--archive",
        help="Verify the original excerpt against the registered record NPZ",
    )
    args = parser.parse_args()
    registered = json.loads(RECEIPT.read_bytes())
    census = json.loads((HERE.parent / "protected-shapes.json").read_bytes())
    enrollment = json.loads((HERE / "archive-enrollment.json").read_bytes())
    if (registered["uri"], registered["etag"]) != (census["source"], census["etag"]):
        raise ValueError("Archive accession differs from the full-core census")
    capture = registered["capture"]
    if args.archive and extract(args.archive, enrollment, census) != capture:
        raise ValueError("Captured observations differ from enrolled archive")
    result = measure(args.topology, capture, enrollment)
    if result["capture_sha256"] != registered["result"]["capture_sha256"]:
        raise ValueError("The capture differs from the enrolled range digest")
    print(json.dumps(result, indent=2, allow_nan=False))


if __name__ == "__main__":
    main()
