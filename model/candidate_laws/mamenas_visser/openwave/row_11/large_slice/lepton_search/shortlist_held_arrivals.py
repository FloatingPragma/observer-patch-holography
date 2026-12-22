"""Test the archived charged-donor shortlist with a matched retained receiver bench."""

import argparse
from collections import Counter
from concurrent.futures import ThreadPoolExecutor
from contextlib import closing
from hashlib import sha256
from itertools import combinations
import json
from math import log, sqrt
import os
from pathlib import Path

import numpy as np

from model.experiments.mamenas_visser_formation.lss202_geometry.topology import ARRAYS
from model.experiments.mamenas_visser_formation.lss202_records import (
    OWNER_SIZE,
    RecordArchive,
    open_source,
)

from . import archive_enrollment as enrollment
from . import composed_clock as composed
from . import measure as native


HERE = Path(__file__).resolve().parent
ENROLLMENT = HERE / "archive-enrollment.json"
RECEIPT = HERE / "shortlist-held-arrivals.json"
SWEEPS = (*enrollment.DISCOVERY, *enrollment.HELD)
SEEDS = (615421, 615433)
SHOTS = 2**18
PHASE_SHOTS = 2**32


def read_range(stream, offset, size):
    """Read an exact independently positioned range on the pinned archive."""
    source = getattr(stream, "raw", stream)
    if hasattr(source, "etag"):
        stop = offset + size - 1
        response = source.client.get_object(
            **source.location, Range=f"bytes={offset}-{stop}", IfMatch=source.etag
        )
        with closing(response["Body"]) as body:
            if response.get("ContentRange") != f"bytes {offset}-{stop}/{source.size}":
                raise ValueError("Unexpected archive response range")
            payload = body.read(size)
    else:
        payload = os.pread(stream.fileno(), size, offset)
    if len(payload) != size:
        raise ValueError("Incomplete observer archive range")
    return payload


def get_topology(path, expected_digest):
    with np.load(path, allow_pickle=False) as src:
        top = native.Topology(
            json.loads(src["metadata"].tobytes()),
            **{name: src[name] for name in ARRAYS},
        )
        assert top.digest() == src["digest"].item() == expected_digest
    return top


def collect(records, topology):
    sealed = ENROLLMENT.read_bytes()
    cohort = json.loads(sealed)
    assert records == cohort["archive"] or not records.startswith("s3://")
    top = get_topology(topology, cohort["topology_digest"])
    base = int(top.meta["address_base"])
    assert top.address_suffixes.shape[1] == 4
    suffixes = top.address_suffixes.view(">u4").ravel()
    core = np.flatnonzero(top.distance <= 2582)
    assert len(core) == cohort["core_owners"]
    ranges = {}
    candidates = []

    with open_source(records) as stream:
        archive = RecordArchive(stream)
        assert archive.owner_count == len(core) and archive.sweeps == 1000
        assert (
            archive.metadata["arm"] == "native" and archive.metadata["radius"] == 2582
        )
        assert archive.metadata["topology_digest"] == cohort["topology_digest"]
        assert (
            archive.metadata["records_sha256"]["words"]
            == cohort["initial_words_sha256"]
        )

        def book_owner(address):
            suffix = int(address) - base
            node = int(np.searchsorted(suffixes, np.uint32(suffix)))
            assert suffixes[node] == suffix
            row = int(np.searchsorted(core, node))
            assert core[row] == node
            offsets = archive.offsets
            ranges[row, "address"] = (
                offsets["owner_bytes"] + OWNER_SIZE * row,
                OWNER_SIZE,
            )
            ranges[row, "word"] = (offsets["words"] + 2 * row, 2)
            for sweep in SWEEPS:
                position = (sweep - 1) * archive.owner_count + row
                ranges[row, sweep, "signs"] = (
                    offsets["sign_banks"] + 33 * position,
                    33,
                )
                ranges[row, sweep, "clicks"] = (
                    offsets["click_words"] + 4 * position,
                    4,
                )
            return node, row

        for donor in cohort["shortlist"]:
            target = donor["marked_gateway"]
            node, row = book_owner(donor["owner"])
            peer, peer_row = book_owner(target["receiver"])
            port, back = donor["marked_port"], target["receiver_port"]
            slot = np.flatnonzero(top.ports[node] == port).item()
            rev = int(top.reverse_slots[node, slot])
            assert top.neighbors[node, slot] == peer and top.ports[peer, rev] == back
            assert (
                top.neighbors[peer, rev] == node
                and top.reverse_slots[peer, rev] == slot
            )
            assert top.distance[node] == donor["radius_from_center"]
            pair = (port, back) if node < peer else (back, port)
            assert native.orientation(*pair) == "nonneighbor"
            candidates.append((donor, row, peer_row, slot, rev, pair))

        with ThreadPoolExecutor(max_workers=12) as workers:
            payloads = dict(
                zip(
                    ranges,
                    workers.map(lambda r: read_range(stream, *r), ranges.values()),
                    strict=True,
                )
            )
        etag = getattr(getattr(stream, "raw", None), "etag", None)

    observations = []
    for donor, row, peer, slot, rev, pair in candidates:
        addresses = [donor["owner"], donor["marked_gateway"]["receiver"]]
        words = []
        ticks = []
        for pos, address in zip((row, peer), addresses, strict=True):
            assert int.from_bytes(payloads[pos, "address"], "big") == int(address)
            words.append(int.from_bytes(payloads[pos, "word"], "little"))
        port = donor["marked_port"]
        back = donor["marked_gateway"]["receiver_port"]
        assert words[0] == 1 << port and not (words[1] >> back & 1)

        masks = [[0, 0], [0, 0]]
        for index, sweep in enumerate(SWEEPS):
            source_signs = payloads[row, sweep, "signs"]
            receiver_signs = payloads[peer, sweep, "signs"]
            assert source_signs[30 + slot] == receiver_signs[30 + rev]
            source_clicks, receiver_clicks = [
                np.frombuffer(payloads[pos, sweep, "clicks"], dtype="<u2").tolist()
                for pos in (row, peer)
            ]
            for role, candidate_port in enumerate((port, donor["control_port"])):
                for station, click in enumerate(source_clicks):
                    masks[role][station] |= (click >> candidate_port & 1) << index
            ticks.append(
                {
                    "sweep": sweep,
                    "gateway_bank": source_signs[30 + slot],
                    "receiver_seam_banks": list(receiver_signs[:30]),
                    "source_click_words": source_clicks,
                    "receiver_click_words": receiver_clicks,
                }
            )
        assert masks == donor["station_masks"]
        observations.append(
            {
                "source_address": addresses[0],
                "receiving_address": addresses[1],
                "radius_from_center": donor["radius_from_center"],
                "archive_rows": [row, peer],
                "sector_words": words,
                "path_gateway_source_and_receiver_ports": [port, back],
                "gateway_generator_order": pair,
                "marked_and_control_masks": masks,
                "appointments": ticks,
            }
        )
    return {
        "archive": cohort["archive"],
        "etag": etag,
        "topology_digest": cohort["topology_digest"],
        "enrollment_sha256": sha256(sealed).hexdigest(),
        "sampled_archive_payload_bytes": sum(size for _, size in ranges.values()),
        "reciprocal_gateway_bank_comparisons": len(observations) * len(SWEEPS),
        "enrolled_station_bits_reproduced": len(observations) * len(SWEEPS) * 4,
        "donors": observations,
    }


def appointment(donor, ticks):
    """Use one clear receiver seam fixed before reading either panel's banks."""
    back = donor["path_gateway_source_and_receiver_ports"][1]
    receiving_word = donor["sector_words"][1]
    seams = [
        (seam, pair)
        for seam, pair in enumerate(native.law.LABELLING)
        if back in pair and not any(receiving_word >> port & 1 for port in pair)
    ]
    if not seams:
        return None, 0
    seam, pair = seams[0]
    chronological = []
    for gateway_tick, seam_tick in combinations(ticks, 2):
        gate_count = min(gateway_tick["gateway_bank"].bit_count(), 4)
        seam_count = min(seam_tick["receiver_seam_banks"][seam].bit_count(), 4)
        if gate_count and seam_count:
            chronological.append(
                {
                    "sweeps": [gateway_tick["sweep"], seam_tick["sweep"]],
                    "cases": [
                        (*donor["gateway_generator_order"], gate_count),
                        (*pair, seam_count),
                    ],
                    "receiving_seam": seam,
                    "third_port": next(port for port in pair if port != back),
                }
            )
    return (chronological[0] if chronological else None), len(chronological)


def work_masks(intervals, parent, shift):
    """Read an additive free-energy ledger from the same three terminal labels."""
    labels = np.array(composed.SITES)
    mark = (labels >= 3).argmax(axis=1)
    two_excited = (labels > 0).all(axis=1) & (mark != 0)
    masks = {
        key: np.zeros(len(labels), bool)
        for key in (
            "resolved_drop_two_collectors",
            "unresolved_drop_two_collectors",
            "positive_work",
            "negative_work",
            "work_compatible_with_zero",
            "unresolved_drop_work_compatible_with_zero",
        )
    }
    lowest_distance = None
    for terminal in np.flatnonzero(two_excited):
        destination = mark[terminal]
        modes = labels[terminal]
        drop = np.zeros((3, 2), dtype=int)
        drop[0, 1] = parent + shift
        drop[destination, 1] = -(modes[destination] - 3 + shift)
        low, high = composed.interval(drop, intervals)
        if high < 0:
            continue
        resolved_drop = low > 0
        masks[
            "resolved_drop_two_collectors"
            if resolved_drop
            else "unresolved_drop_two_collectors"
        ][terminal] = True
        work = -drop
        work[1:, 0] -= shift
        clear = np.flatnonzero(modes < 3)
        work[clear, 0] += modes[clear] + shift
        low, high = composed.interval(work, intervals)
        if not resolved_drop:
            masks["unresolved_drop_work_compatible_with_zero"][terminal] = (
                low <= 0 <= high
            )
            continue
        name, distance = "work_compatible_with_zero", 0.0
        if low > 0:
            name, distance = "positive_work", low
        elif high < 0:
            name, distance = "negative_work", -high
        masks[name][terminal] = True
        lowest_distance = (
            distance if lowest_distance is None else min(lowest_distance, distance)
        )
    return masks, lowest_distance


def compare(cases, source_row, panel, calibration_comparisons):
    words = composed.reference_words(cases)
    drives = words[0], words[2]
    retained = {
        "active": composed.retained(drives, False),
        "parked": composed.retained(drives, True),
    }
    packed = np.ravel_multi_index(composed.COORDINATES, (6, 6, 6))
    labels = np.array(composed.SITES)
    mark_location = (labels >= 3).argmax(axis=1)
    histograms = []
    for seed in SEEDS:
        random = np.random.SeedSequence([seed, source_row, panel])
        phase_rng, count_rng = map(np.random.default_rng, random.spawn(2))
        frames, _, readings = composed.phase_calibration(words, phase_rng)
        intervals = np.zeros((3, 2, 2))
        for read in readings:
            start, stop = native.angle_read(read["banks"], calibration_comparisons)
            interval = [-stop, -start]
            assert interval[0] < read["gap"] < interval[1]
            intervals[read["site"], read["sector"]] = interval
            read["interval_99"] = interval

        basis = np.kron(np.kron(frames[0], frames[1]), frames[2])[
            np.ix_(packed, packed)
        ]
        result = {"seed": seed, "phase_readings": readings, "arms": {}}
        for name, steps in retained.items():
            matrices = np.array([basis.conj().T @ step @ basis for step in steps])
            parents = []
            for parent in range(3):
                start = composed.SITES.index((parent + 3, 0, 0))
                probability = abs(matrices[:, :, start]) ** 2
                np.testing.assert_allclose(probability.sum(), 1, rtol=0, atol=2e-12)
                np.testing.assert_allclose(
                    [probability[:, mark_location == site].sum() for site in range(3)],
                    [0.5, 0.25, 0.25],
                    rtol=0,
                    atol=2e-12,
                )
                bins = count_rng.multinomial(
                    SHOTS, probability.ravel() / probability.sum()
                ).reshape(probability.shape)
                line = {
                    "prepared_source_rung": parent,
                    "mark_location_counts_by_sign_word": [
                        [int(sign[mark_location == site].sum()) for site in range(3)]
                        for sign in bins
                    ],
                    "work_readouts": {},
                }
                for ruler, shift in composed.RULERS.items():
                    masks, distance = work_masks(intervals, parent, shift)
                    line["work_readouts"][ruler] = {
                        "terminal_bins": {
                            key: int(mask.sum()) for key, mask in masks.items()
                        },
                        "events_by_sign_word": {
                            key: bins[:, mask].sum(axis=1).tolist()
                            for key, mask in masks.items()
                        },
                        "minimum_work_distance_from_zero_radians_for_resolved_drop": distance,
                    }
                parents.append(line)
            result["arms"][name] = parents
        histograms.append(result)
    # With the first comparison removed, the two remaining sites cannot acquire the source mark.
    for parent in range(3):
        for sign in (1, -1):
            wave = np.zeros((6, 6, 6), complex)
            wave[parent + 3, 0, 0] = 1
            drive = drives[1] if sign < 0 else np.eye(6)
            branch = native.turn((wave + sign * wave.swapaxes(1, 2)) / 2, (1, 2), drive)
            np.testing.assert_array_equal(branch[:3], 0)
    return {
        "readouts": histograms,
        "severed_first_gateway_remote_arrival_probability": 0.0,
    }


def run(archive_evidence):
    qualifying = []
    no_appointment = []
    summary = {
        "active": Counter(),
        "parked": Counter(),
        "severed": Counter(
            {
                "matched_start_menu": 0,
                "inter_owner_mark_receipts": 0,
                "final_seam_endpoint_mark_receipts": 0,
            }
        ),
    }
    for donor in archive_evidence["donors"]:
        for panel, start in enumerate((0, 4)):
            selected, count = appointment(
                donor, donor["appointments"][start : start + 4]
            )
            ticket = {
                "source_core_row": donor["archive_rows"][0],
                "panel": panel,
                "positive_chronological_pairs_of_six": count,
            }
            if selected is None:
                no_appointment.append(ticket)
            else:
                qualifying.append({**ticket, **selected})
    calibration_comparisons = len(qualifying) * 6 * len(SEEDS)
    for path in qualifying:
        evidence = compare(
            path["cases"],
            path["source_core_row"],
            path["panel"],
            calibration_comparisons,
        )
        path.update(evidence)
        for station in path["readouts"]:
            summary["severed"]["matched_start_menu"] += SHOTS * 3
            for arm, parents in station["arms"].items():
                for events in parents:
                    tally = summary[arm]
                    tally["original_starts"] += SHOTS
                    _, middle, terminal = np.array(
                        events["mark_location_counts_by_sign_word"]
                    ).sum(axis=0)
                    tally["inter_owner_mark_receipts"] += int(middle + terminal)
                    tally["final_seam_endpoint_mark_receipts"] += int(terminal)
                    for ruler, readout in events["work_readouts"].items():
                        for kind, counts in readout["events_by_sign_word"].items():
                            tally[f"{ruler}_{kind}"] += sum(counts)
    comparisons = {}
    starts = summary["active"]["original_starts"]
    assert starts == summary["parked"]["original_starts"]
    if starts:
        n = len(composed.RULERS)
        # Hoeffding for the difference of two equally sized independent sets of Bernoulli starts.
        radius = sqrt(log(2 * n / 0.01) / starts)
        for ruler in composed.RULERS:
            key = f"{ruler}_resolved_drop_two_collectors"
            difference = (summary["active"][key] - summary["parked"][key]) / starts
            comparisons[ruler] = {
                "active_minus_parked_per_start": difference,
                "simultaneous_99_sampling_interval": [
                    difference - radius,
                    difference + radius,
                ],
            }
    return {
        "schema": "oph.mamenas-visser.lss202.retained-shortlist-arrivals.v1",
        "preparation": "fresh calibrated source rung herald and two ground clear references on the selected archive addresses",
        "clock": "local chronological no-swap words, gaps in radians per registered two-contact word",
        "terminal_work": "additive output minus input energy of three independently calibrated readout rulers on the same event",
        "swapping_control": "both archived turns parked with retained projections",
        "cut_control": "exact empty remote support on the matched start menu with the first projection removed and the second comparison retained",
        "archive_appointments": archive_evidence,
        "original_starts_per_rung_arm_and_station": SHOTS,
        "phase_starts_per_quadrature": PHASE_SHOTS,
        "clock_interval_family_size": calibration_comparisons,
        "sign_order": native.SIGNS,
        "tested_candidates": len({path["source_core_row"] for path in qualifying}),
        "excluded_panels": no_appointment,
        "registered_paths": qualifying,
        "summary": summary,
        "resolved_drop_and_two_collectors_active_vs_parked": comparisons,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("records", nargs="?")
    parser.add_argument("topology", type=Path, nargs="?")
    parser.add_argument("--cached-readings", type=Path)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    if bool(args.records) != bool(args.topology) or (
        args.records and args.cached_readings
    ):
        parser.error("supply either both archive and topology or cached readings")
    if args.cached_readings:
        readings = json.loads(args.cached_readings.read_bytes())
    elif args.records and args.topology:
        readings = collect(args.records, args.topology)
    else:
        readings = json.loads(RECEIPT.read_bytes())["archive_appointments"]
    result = run(readings)
    payload = (
        json.dumps(result, separators=(",", ":"), allow_nan=False) + "\n"
    ).encode()
    if args.write:
        RECEIPT.write_bytes(payload)
    elif RECEIPT.read_bytes() != payload:
        raise SystemExit("Retained shortlist observer comparisons differ")
    print(
        json.dumps(
            {
                "donors": result["tested_candidates"],
                "paths": len(result["registered_paths"]),
                "summary": result["summary"],
            },
            indent=2,
        )
    )


if __name__ == "__main__":
    main()
