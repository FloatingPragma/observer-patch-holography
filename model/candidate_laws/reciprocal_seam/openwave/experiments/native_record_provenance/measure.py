"""Infer native primary transfer branches from two archived signed receiver records."""

import argparse
from itertools import product
import json
from pathlib import Path

import numpy as np

from .capture import LAST_TICK, extract

HERE = Path(__file__).resolve().parent


def summarize_origins(window):
    rows = window["prefix"]
    assert all(reported == prepared for _, _, _, reported, prepared, _, _ in rows)
    table = [[0] * 3 for _ in range(3)]
    for _, _, _, reported, _, settled, _ in rows:
        table[reported][settled] += 1
    earliest = next(row for row in rows if row[4] != row[5])
    a, b, s, t, left, right, flux, peer_flux = window["first_changed_origin_seam"]
    paired = next(row for row in rows if row[1] == b)
    assert earliest[1] == a and earliest[4:7] == [2, 1, 2] and paired[4:7] == [0, 1, 2]
    assert left >> 4 == right >> 4 == 1
    assert (left & 3, right & 3) == (2, 0) and (left >> 2 & 3, right >> 2 & 3) == (0, 2)
    assert flux == -peer_flux == 3
    return {
        "observer_0_version_0_origin": rows[0],
        "origin_reports_versions_0_through_12": len(rows),
        "reported_by_settled_load_0_1_2": table,
        "postrepair_changes_hidden_by_origin_payload": sum(
            table[i][j] for i in range(3) for j in range(3) if i != j
        ),
        "first_changed_origin_and_its_partner": [earliest, paired],
        "outward_primary_flux_e_over_three": [flux, peer_flux],
        "local_slots_of_this_formation": [s, t],
    }


def response(window):
    edges = window["field_edges"]
    positions = {(row[0], row[1]): j for j, row in enumerate(edges)}
    targets = [positions[tuple(p)] for p in window["field_receivers"]]
    sources = []
    actual_bits = []
    for j, (a, b, _, _, left, right, value, peer) in enumerate(edges):
        assert (left >> 4) == (right >> 4) and (left & 3) == (right >> 2 & 3)
        assert (right & 3) == (left >> 2 & 3) and value == -peer
        if left >> 4 == 1:
            # The two attainable transfer values follow from the ordered double/vacancy
            # inputs and the complementary sharp weak outcomes in the primary comparison.
            assert {left & 3, right & 3} == {0, 2}
            signed = 3 if left & 3 == 2 else -3
            assert value in (0, signed)
            sources.append((j, signed))
            actual_bits.append(int(value != 0))
        else:
            assert left >> 4 == 0 and value == 0
    C = np.zeros((len(edges), len(window["field_faces"])), dtype=int)
    for col, face in enumerate(window["field_faces"]):
        for a, b in zip(face, face[1:] + face[:1], strict=True):
            C[positions[tuple(sorted((a, b)))], col] = 1 if a < b else -1
    # E-only recurrence independent of the released two-register field producer.
    # x[t] = 9**t E[t]; all columns are transfers on individual candidate seams.
    x = np.zeros((len(edges), len(sources)), dtype=object)
    for col, (j, signed) in enumerate(sources):
        x[j, col] = signed
    laplacian = C @ C.T
    previous = None
    matrices = []
    for _ in range(LAST_TICK + 1):
        matrices.append(np.asarray(x[targets], dtype=np.int64))
        following = (
            9 * x if previous is None else 18 * x - 81 * previous
        ) - laplacian @ x
        previous, x = x, following
    return targets, sources, actual_bits, C, matrices


def assay(window):
    targets, sources, actual_bits, C, matrices = response(window)
    samples = np.asarray(window["r3000_signed_field_numerators"])
    frozen = np.asarray(list(product((0, 1), repeat=len(sources))))
    acquisition, held = [], []
    tick_eight_separation = []
    for tick, matrix in enumerate(matrices):
        # Choose the set of possible forecasts BEFORE opening this tick's held data.
        outputs = frozen @ matrix.T
        predictions = sorted({tuple(map(int, p)) for p in outputs})
        observed = samples[tick].tolist()
        assert tuple(observed) in predictions
        if tick not in (0, 1, 2, 4):
            if tick == 8:
                first, second = predictions
                tick_eight_separation = [
                    abs(a - b) for a, b in zip(first, second, strict=True)
                ]
            else:
                assert len(predictions) == 1
            held.append(
                {
                    "field_tick": tick,
                    "possible_outward_numerators": predictions,
                    "observed": observed,
                }
            )
        if tick in (0, 1, 2, 4, 8):
            frozen = frozen[np.all(outputs == observed, axis=1)]
            resolved = np.flatnonzero(np.ptp(frozen, axis=0) == 0)
            acquisition.append(
                {
                    "field_tick": tick,
                    "compatible_assignments": len(frozen),
                    "resolved_source_indices": resolved.tolist(),
                    "possible_readings_before_opening": len(predictions),
                }
            )
    invisible = [
        k for k, (j, _) in enumerate(sources) if not C[j].any() and j not in targets
    ]
    assert len(frozen) == 2 ** len(invisible) and np.any(
        np.all(frozen == actual_bits, axis=1)
    )
    for col in invisible:
        assert all(not matrix[:, col].any() for matrix in matrices)
    source_info = []
    for k, (j, signed) in enumerate(sources):
        a, b, *_ = window["field_edges"][j]
        source_info.append(
            {
                "endpoints": [a, b],
                "nonzero_alternative_in_thirds": signed,
                "archived_branch": actual_bits[k],
                "active_incident_faces": int(np.count_nonzero(C[j])),
            }
        )
    return {
        "release": window["release"],
        "level": window["level"],
        "seed": window["seed"],
        "slice_manifest_sha256": window["slice_manifest_sha256"],
        "field_manifest_sha256": window["field_manifest_sha256"],
        "chart": window["field_chart_digest"],
        "enrolled_seams": len(C),
        "enrolled_faces": C.shape[1],
        "journal": summarize_origins(window),
        "field_station_arrivals": window["field_station_arrivals"],
        "strict_primary_transfers": source_info,
        "field_receivers": window["field_receivers"],
        "inference": acquisition,
        "held_field_ticks": held,
        "separation_of_two_tick_eight_predictions_in_numerators": tick_eight_separation,
        "unobservable_source_indices_at_all_ticks": invisible,
        "remaining_assignments": frozen.tolist(),
    }


def json_text(v):
    return json.dumps(v, indent=2) + "\n"


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--archive", type=Path)
    cli.add_argument(
        "--rehash-bulk",
        action="store_true",
        help="Authenticate the full native arrays and version-index binaries",
    )
    cli.add_argument("--write", action="store_true")
    args = cli.parse_args()
    if (args.rehash_bulk or args.write) and args.archive is None:
        cli.error("--write and --rehash-bulk require --archive")
    path = HERE / "windows.json"
    if args.archive is None:
        window = json.loads(path.read_bytes())
    else:
        window = extract(args.archive, args.rehash_bulk)
        if args.write:
            path.write_text(json.dumps(window, separators=(",", ":")) + "\n")
        else:
            assert window == json.loads(path.read_bytes())
    report = assay(window)
    dest = HERE / "readings.json"
    if args.write:
        dest.write_text(json_text(report))
    else:
        assert json_text(report) == dest.read_text()
    print(
        report["journal"]["postrepair_changes_hidden_by_origin_payload"],
        [r["compatible_assignments"] for r in report["inference"]],
        report["remaining_assignments"],
    )


if __name__ == "__main__":
    main()
