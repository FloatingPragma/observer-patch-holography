"""A separately launched port probe with the same Level 13 compact excitation present or absent."""

import argparse
from hashlib import sha256
from itertools import combinations
import json
from math import comb
from pathlib import Path

import numpy as np
from scipy.sparse import coo_matrix, diags
from scipy.sparse.linalg import expm_multiply
from scipy.stats import beta

HERE = Path(__file__).resolve().parent
SOURCE = HERE.parent / "row_19/level13-collider.json"
RESULT = HERE / "level13-material-probe.json"
TIMES = (0, 0.25, 0.5, 1, 2)
SHOTS = 262144


def graph(fixture, radius):
    cells = [c for c in fixture["cells"] if c["ring"] <= radius]
    n = 12 * len(cells)
    adjacency = [[] for _ in range(n)]
    edges = [
        (12 * i + a, 12 * i + b)
        for i in range(len(cells))
        for a, b in fixture["local_edges"]
    ]
    edges.extend(
        (12 * i + a, 12 * j + b)
        for i, a, j, b in fixture["gateways"]
        if i < len(cells) and j < len(cells)
    )
    for a, b in edges:
        adjacency[a].append(b)
        adjacency[b].append(a)
    return adjacency


def exchange(adjacency, sectors):
    """Restriction of sum_e (I-SWAP_e)/2 to a fixed count of weak-down readings."""
    basis = list(combinations(range(len(adjacency)), sectors))
    index = {pair: k for k, pair in enumerate(basis)}
    rows, cols = [], []
    for i, sites in enumerate(basis):
        for site in sites:
            other = set(sites) - {site}
            for v in adjacency[site]:
                if v not in other:
                    rows.append(i)
                    cols.append(index[tuple(sorted(other | {v}))])
    off = coo_matrix(
        (np.full(len(rows), -0.5), (rows, cols)), shape=(len(basis), len(basis))
    ).tocsr()
    assert (off - off.T).nnz == 0 and len(basis) == comb(len(adjacency), sectors)
    return off + diags(-np.asarray(off.sum(axis=1)).ravel()), index


def reported(p, rng):
    # Counts on fresh incoming replicas. Quantize far below sampling precision for portability.
    p = round(float(p), 10)
    assert 0 <= p <= 1
    return {
        "predicted_probability": p,
        "yes": int(rng.binomial(SHOTS, p)),
        "issued": SHOTS,
    }


def labeled_generator(adjacency):
    """Independent direct whole-stock swap for two different internal labels."""
    indices = {
        (i, j): k
        for k, (i, j) in enumerate(
            (i, j)
            for i in range(len(adjacency))
            for j in range(len(adjacency))
            if i != j
        )
    }
    row, col = [], []
    for (i, j), k in indices.items():
        moves = [(h, j) for h in adjacency[i] if h != j]
        moves.extend((i, h) for h in adjacency[j] if h != i)
        if j in adjacency[i]:
            moves.append((j, i))
        for target in moves:
            row.append(k)
            col.append(indices[target])
    off = coo_matrix(
        (np.full(len(row), -0.5), (row, col)), shape=(len(indices), len(indices))
    ).tocsr()
    assert (off - off.T).nnz == 0
    return off + diags(-np.asarray(off.sum(axis=1)).ravel()), indices


def run_patch(fixture, radius, rng):
    adjacency = graph(fixture, radius)
    h1, _ = exchange(adjacency, 1)
    h2, index = exchange(adjacency, 2)
    ports = [
        fixture["source_gateway"],
        12 * fixture["partner_index"] + fixture["partner_gateway"],
    ]
    compact = np.zeros(len(adjacency))
    start = 12 * fixture["partner_index"]
    compact[start : start + 12] = fixture["partner_compact_mode"]
    assert ports[1] in adjacency[ports[0]]
    assert np.allclose(h1 @ compact, 3 * compact, atol=1e-10) and np.isclose(
        compact @ compact, 1
    )
    assert np.max(np.abs(compact[ports])) < 1e-12
    ordinary = np.zeros((len(adjacency), 2))
    two = np.zeros((len(index), 2))
    rows_for_detector = []
    for col, launch in enumerate(ports):
        ordinary[launch, col] = 1
        for i in np.flatnonzero(compact):
            two[index[tuple(sorted((i, launch)))], col] = compact[i]
        detector = ports[1 - col]
        rows_for_detector.append(
            (
                [
                    index[tuple(sorted((i, detector)))]
                    for i in range(len(adjacency))
                    if i != detector
                ],
                compact[np.arange(len(adjacency)) != detector],
            )
        )
    results = {}
    short_time = {}
    first_one = h1 @ ordinary
    first_two = h2 @ two
    for col, label in enumerate(("toward_compact_cell", "away_from_compact_cell")):
        idx, mode = rows_for_detector[col]
        incoming = first_one[ports[1 - col], col]
        symmetric = first_two[idx, col]
        labeled = (symmetric + incoming * mode) / 2
        coefficients = [incoming**2, symmetric @ symmetric, labeled @ labeled]
        assert np.allclose(coefficients, 0.25)
        short_time[label] = [round(float(x), 10) for x in coefficients]
    if radius == 1:
        tagged_h, tagged_index = labeled_generator(adjacency)
        tagged_start = np.zeros((len(tagged_index), 2))
        for col, launch in enumerate(ports):
            for i in np.flatnonzero(compact):
                tagged_start[tagged_index[launch, i], col] = compact[i]
    for t in TIMES:
        psi = expm_multiply(-1j * t * h1, ordinary) if t else ordinary
        pair = expm_multiply(-1j * t * h2, two) if t else two
        assert np.allclose((abs(pair) ** 2).sum(axis=0), 1, atol=1e-9)
        if radius == 1:
            direct = (
                expm_multiply(-1j * t * tagged_h, tagged_start) if t else tagged_start
            )
        results[str(t)] = {}
        for col, label in enumerate(("toward_compact_cell", "away_from_compact_cell")):
            idx, mode = rows_for_detector[col]
            remaining = pair[idx, col]
            blank = abs(psi[ports[1 - col], col]) ** 2
            click = np.vdot(remaining, remaining).real
            kept = abs(np.vdot(mode, remaining)) ** 2
            assert kept <= click + 1e-12
            # In the antisymmetric label sector whole-stock exchange is the exterior
            # square of the one-label propagator. The original mode is zero at the
            # detector. Add its oriented determinant to the symmetric amplitude to
            # select the external tracer, including exchange of adjacent unlike labels.
            detector = ports[1 - col]
            tagged = (remaining + psi[detector, col] * np.exp(-3j * t) * mode) / 2
            tag_click = np.vdot(tagged, tagged).real
            tag_kept = abs(np.vdot(mode, tagged)) ** 2
            if radius == 1:
                order = [
                    tagged_index[detector, i]
                    for i in range(len(adjacency))
                    if i != detector
                ]
                assert np.allclose(tagged, direct[order, col], atol=1e-10)
            results[str(t)][label] = {
                "probe_only": reported(blank, rng),
                "compact_only": reported(0, rng),
                "compact_and_probe": reported(click, rng),
                "arrival_and_original_compact_mode": reported(kept, rng),
                "distinguishable_tracer_arrival": reported(tag_click, rng),
                "tracer_arrival_and_original_compact_mode": reported(tag_kept, rng),
            }
    return {
        "cells": len(adjacency) // 12,
        "ports": len(adjacency),
        "two_stock_basis": len(index),
        "initial_probability_over_exposure_squared_blank_weak_tracer": short_time,
        "readings": results,
    }


def directional_discriminator(sources):
    """Family-wise exact binomial intervals at the final registered outward reading."""
    alpha = 0.01 / 6
    comparisons = []
    for s in sources:
        read = s["exchange_patch_radius_comparisons"]["3"]["readings"]["2"][
            "away_from_compact_cell"
        ]
        intervals = {}
        for name in (
            "probe_only",
            "compact_and_probe",
            "distinguishable_tracer_arrival",
        ):
            yes, n = read[name]["yes"], read[name]["issued"]
            intervals[name] = [
                round(float(beta.ppf(alpha / 2, yes, n - yes + 1)), 8),
                round(float(beta.ppf(1 - alpha / 2, yes + 1, n - yes)), 8),
            ]
        minimum_mismatch = (
            read["compact_and_probe"]["predicted_probability"]
            - read["distinguishable_tracer_arrival"]["predicted_probability"]
        ) / 2
        comparisons.append(
            {
                "rank": s["birth"]["formation_rank"],
                "simultaneous_99_percent_count_intervals": intervals,
                "minimum_max_absolute_error_for_one_common_pointer_probability": round(
                    minimum_mismatch, 10
                ),
            }
        )
    return comparisons


def recoil(fixture, rng):
    """Test a signed cellwise potential on the same heralded partner mode."""
    adjacency = graph(fixture, 3)
    h, _ = exchange(adjacency, 1)
    n = len(adjacency)
    home = slice(12 * fixture["partner_index"], 12 * (fixture["partner_index"] + 1))
    prepared = np.zeros((n, 2))
    prepared[home, 0] = fixture["partner_compact_mode"]
    prepared[fixture["source_gateway"], 1] = 1
    potential = np.zeros(n)
    potential[:12] = -0.5
    potential[home] = 0.5
    outputs = {}
    for name, gains in (
        ("held", (0, 0)),
        ("forward", (1, 1)),
        ("reverse", (-1, -1)),
        ("echo", (1, -1)),
    ):
        vectors = prepared.astype(complex)
        observations = []
        integrated = 0
        for i, gain in enumerate(gains, 1):
            gen = h + diags(gain * potential)
            vectors = expm_multiply(-4j * gen, vectors)
            integrated += 4 * gain / 2
            ref = prepared[:, 0] * np.exp(-12j * i)
            cross = np.vdot(ref, vectors[:, 0])
            assert abs(cross - np.exp(-1j * integrated)) < 1e-10
            observations.append(
                {
                    "exposure": 4 * i,
                    "compact_source_in_original_cell": reported(
                        np.linalg.norm(vectors[home, 0]) ** 2, rng
                    ),
                    "gateway_control_enters_same_cell": reported(
                        np.linalg.norm(vectors[home, 1]) ** 2, rng
                    ),
                    "ramsey_x_against_held_compact_replica": reported(
                        (1 + cross.real) / 2, rng
                    ),
                    "ramsey_y_against_held_compact_replica": reported(
                        (1 + cross.imag) / 2, rng
                    ),
                }
            )
        outputs[name] = observations
    return outputs


def calculate():
    raw = SOURCE.read_bytes()
    rng = np.random.default_rng(2026120213)
    recoil_rng = np.random.default_rng(2026120214)
    sources = []
    for source in json.loads(raw)["measurements"]:
        f = source["fixture"]
        scopes = {str(r): run_patch(f, r, rng) for r in (1, 2, 3)}
        sources.append(
            {
                "birth": source["birth"],
                "compact_station": source["birth"]["partner_offset"],
                "exchange_patch_radius_comparisons": scopes,
                "signed_cell_potential_recoil": recoil(f, recoil_rng),
            }
        )
    return {
        "seed": 2026120213,
        "source_sha256": sha256(raw).hexdigest(),
        "level": 13,
        "exposures": TIMES,
        "instrument": "Homogeneous blank-collar exchange with all in-aperture links active and a fixed open outer boundary per patch. Conditional preparation of the confirmed compact branch at the originally vacant partner. Compare a separate weak-down launch and an orthogonal one-stock tracer label at either forming mouth. Read the opposite port and separately acquire joint arrival and compact projection on the remaining stock.",
        "matched_empty_response_test": directional_discriminator(sources),
        "sources": sources,
    }


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--verify", action="store_true")
    args = cli.parse_args()
    result = calculate()
    if args.verify:
        if json.loads(json.dumps(result)) != json.loads(RESULT.read_bytes()):
            raise ValueError("Paired readings differ from the receipt")
        print(
            "Verified both directional probes on both source births at three aperture sizes."
        )
    else:
        print(json.dumps(result, indent=2, allow_nan=False))
