"""Apply the frozen local polarization-route test to staggered repair controls."""

import argparse
from hashlib import sha256
import json

from . import photon_routes_replay as routes

DESIGN = routes.HERE / "photon_routes_held_design.json"
RECEIPT = routes.HERE / "photon_routes_held.json"


def evaluate():
    specification = json.loads(DESIGN.read_bytes())
    for key, path in (
        ("route_census_sha256", routes.CENSUS),
        ("archived_ranges_sha256", routes.SOURCE),
        ("exploratory_response_sha256", routes.RESULT),
    ):
        assert sha256(path.read_bytes()).hexdigest() == specification["source"][key]
    starts = tuple(s - 1 for s in specification["held_parked_sweeps"])
    assert not set(starts) & set(routes.IMPULSES)
    assert len(starts) == 16 and specification["sweeps_per_intervention"] == routes.LAGS
    result = routes.run(starts)
    links = result["registered_receiving_links"]
    readers = []
    witnesses = {w["reader"]: w["witness"] for w in result["exclusive_wave_witnesses"]}
    for i, link in enumerate(links):
        row = link["reader"]
        if row not in witnesses:
            continue
        peak = []
        bits = []
        for trial in result["paired_controls"]:
            peak.append(
                round(
                    max(
                        abs(p["minus_probability_change_by_link"][i])
                        for p in trial["lags"][1:-1]
                    )
                    / 9,
                    9,
                )
            )
            bits.append(sum(p["changed_sign_bits_by_link"][i] for p in trial["lags"]))
        readers.append(
            {
                "reader": row,
                "witness": witnesses[row],
                "hops": link["donor_to_reader_hops"],
                "peak_witness_laplacian_by_start": peak,
                "changed_sign_bits_by_start": bits,
                "starts_with_resolved_residual": sum(p > 1e-8 for p in peak),
                "starts_with_different_shared_bits": sum(n > 0 for n in bits),
            }
        )
    assert len(readers) == len(witnesses) == 4
    assert sum(r["hops"] == 2 for r in readers) == 2
    return {
        "design_sha256": sha256(DESIGN.read_bytes()).hexdigest(),
        "parked_sweeps": specification["held_parked_sweeps"],
        "two_hop_shared_record_gate": all(
            r["starts_with_different_shared_bits"] > 0
            for r in readers
            if r["hops"] == 2
        ),
        "exclusive_wave_witness_gate": all(
            r["starts_with_resolved_residual"] > 0 for r in readers
        ),
        "all_exterior_terminal_bit_and_probability_changes": result[
            "exterior_terminal_bit_and_probability_changes"
        ],
        "witness_results": readers,
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    report = evaluate()
    if args.write:
        RECEIPT.write_text(json.dumps(report, indent=2, allow_nan=False) + "\n")
    elif json.loads(RECEIPT.read_text()) != report:
        raise SystemExit("Staggered route replay mismatch")
    for row in report["witness_results"]:
        print(
            row["reader"],
            row["starts_with_resolved_residual"],
            row["starts_with_different_shared_bits"],
        )
