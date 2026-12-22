"""Test whether one temporal profile accounts for the measured triplet pulse response."""

import argparse
import json
from math import log, sqrt

import numpy as np

from model.candidate_laws.mamenas_visser import candidate as law
from model.experiments.mamenas_visser_formation.center_clock import trace_angle
from model.experiments.mamenas_visser_formation.lss202_records import (
    RecordArchive,
    open_source,
    read_bytes,
)

from .family_response import (
    BATCH,
    HERE,
    REPETITIONS,
    RESULT as COHORT,
    launch_arms,
    native_prefix,
    post,
    turn_table,
)


OBSERVED = HERE / "family-pulse-archive.json"
RESULT = HERE / "family-pulse.json"
DATES = (997, 998, 999, 1000)
STATIONS = (602211, 602212)


def verify_archive(location, cohort, originals):
    with open_source(location) as stream:
        archive = RecordArchive(stream)
        if archive.metadata["topology_digest"] != originals["topology_digest"]:
            raise ValueError("Topology differs from the enrolled slice")
        etag = getattr(getattr(stream, "raw", None), "etag", None)
        if etag is not None and etag != originals["etag"]:
            raise ValueError("S3 object has changed")
        for site in cohort["panels"]:
            row = site["row"]
            address = read_bytes(stream, archive.offsets["owner_bytes"] + 52 * row, 52)
            assert int.from_bytes(address, "big") == int(site["owner"])
            for s in DATES:
                i = (s - 1) * archive.owner_count + row
                stored = originals["rows"][str(row)][str(s)]
                assert (
                    read_bytes(stream, archive.offsets["sign_banks"] + 33 * i, 33).hex()
                    == stored["banks_hex"]
                )
                pair = read_bytes(stream, archive.offsets["click_words"] + 4 * i, 4)
                np.testing.assert_array_equal(np.frombuffer(pair, dtype="<u2"), stored["readers"])


def trace_pulse(seed, site, start, basis, internal, external, gate_counts):
    rng = np.random.default_rng(np.random.SeedSequence([seed, site["row"]]))
    arms = launch_arms(start, basis)
    counts = np.zeros((len(DATES), 6, 12), dtype=np.int64)
    for offset in range(0, REPETITIONS, BATCH):
        n = min(REPETITIONS - offset, BATCH)
        records = np.broadcast_to(arms, (n, 6, 12, 3)).copy()
        for date, (s, bank) in enumerate(zip(DATES, gate_counts, strict=True)):
            order = range(30) if s % 2 else reversed(range(30))
            for j in order:
                post(records, *law.LABELLING[j], rng.random((n, 1, 8)), internal[j])
            # This archived fair bank is source-independent. Its measured turn
            # synchronizes the signed arms without prescribing their internal banks.
            p = site["port"]
            records[:, :, p, :] = records[:, :, p, :] @ external[bank].T
            counts[date] += np.count_nonzero(
                rng.random((n, 1, 12)) < 1 - records[:, :, :, 0] ** 2, axis=0
            )
    differentials = (counts[:, :3] - counts[:, 3:]).transpose(0, 2, 1) / (2 * REPETITIONS)
    reduced = (basis.T @ differentials).reshape(len(DATES), 9)
    singular = np.linalg.svd(reduced, compute_uv=False)
    return {
        "reader_counts": counts.tolist(),
        "triplet_history_singular_values": np.round(singular, 8).tolist(),
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--archive", help="Optionally compare all 592 enrolled bytes to the original NPZ or S3 URI"
    )
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    cohort = json.loads(COHORT.read_bytes())
    originals = json.loads(OBSERVED.read_bytes())
    assert (
        cohort["topology_digest"] == originals["topology_digest"]
        and cohort["source"] == originals["uri"]
    )
    if args.archive:
        verify_archive(args.archive, cohort, originals)
    axes = law.port_vectors()[0]
    basis = axes / np.linalg.norm(axes, axis=0)
    entries = len(DATES) * len(STATIONS) * len(cohort["panels"]) * 12 * 3
    entry_error = sqrt(log(2 * entries / 0.01) / (2 * REPETITIONS))
    # Each date contributes 36 signed probability entries. Orthogonal
    # projection cannot increase the Frobenius norm of their errors.
    singular_error = sqrt(36 * len(DATES)) * entry_error
    results = []
    for site in cohort["panels"]:
        observed = originals["rows"][str(site["row"])]
        banks = {s: bytes.fromhex(observed[str(s)]["banks_hex"]) for s in DATES}
        clicks = {s: observed[str(s)]["readers"] for s in DATES}
        internal = [turn_table(site["sector"], p, q) for p, q in law.LABELLING]
        external = turn_table(site["sector"], *site["forward_ports"])
        start = native_prefix(site, clicks, internal, external, before_sweep=DATES[0], banks=banks)
        gate = [banks[s][30 + site["local_slot"]].bit_count() for s in DATES]
        exposure = np.cumsum([trace_angle(external[k]) for k in gate])
        stations = [trace_pulse(seed, site, start, basis, internal, external, gate) for seed in STATIONS]
        for station in stations:
            station["resolved_temporal_rank_lower_bound"] = sum(
                value > singular_error for value in station["triplet_history_singular_values"]
            )
        results.append(
            {
                "row": site["row"],
                "shared_gateway_sign_counts": gate,
                "cumulative_shared_turn_radians": np.round(exposure, 8).tolist(),
                "stations": stations,
            }
        )
    result = {
        "dates": list(DATES),
        "repetitions_per_arm_per_station": REPETITIONS,
        "stations": list(STATIONS),
        "original_bytes_enrolled": len(DATES) * len(results) * (33 + 4),
        "original_sign_banks_reconstructed": len(DATES) * len(results) * 31,
        "original_reader_bits_reconstructed": len(DATES) * len(results) * 24,
        "simultaneous_99_singular_error": round(singular_error, 8),
        "sites": results,
    }
    if args.write:
        RESULT.write_text(json.dumps(result, indent=2, allow_nan=False) + "\n")
    elif json.loads(RESULT.read_bytes()) != result:
        raise ValueError("Clocked pulse response differs from the deposit")
    print("Simultaneous norm error:", singular_error)
    for s in results:
        print(
            s["row"],
            s["cumulative_shared_turn_radians"],
            [lab["triplet_history_singular_values"] for lab in s["stations"]],
        )


if __name__ == "__main__":
    main()
