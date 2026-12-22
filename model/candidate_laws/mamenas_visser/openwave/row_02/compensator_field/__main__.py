"""Calibrate the electric work of the three compensated placements."""

import argparse
from collections import deque
import gzip
from itertools import pairwise
import json
from pathlib import Path

import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import spsolve

from model.experiments.mamenas_visser_formation import reader

from ...observer_atlas.smart_batch.records import digest, radius
from ..local_rest_work import measure as local


HERE = Path(__file__).parent
ARCHIVE_WITNESS = HERE / "gateways.json"
RECEIPT = HERE / "records.json.gz"
PORTS = (1, 0, 5)
NEUTRAL = 11
OWNERS = (185, 1642)
SEEDS = (202997, 203011)
SHOTS = 2**38
FIELD_LIMIT = 1
ENERGY_LIMIT = 256
DRIVE = 0.23
TOL = 2e-10


def shortest_path(start, end, adjacent):
    parents = {start: None}
    pending = deque([start])
    while pending:
        home = pending.popleft()
        if home == end:
            path = [end]
            while parents[path[-1]] is not None:
                path.append(parents[path[-1]])
            return path[::-1]
        for target in sorted(adjacent(home)):
            if target not in parents:
                parents[target] = home
                pending.append(target)
    raise ValueError("No path connects the enrolled observers")


def enrollment(archive, cfg):
    def adjacent(owner):
        for slot in range(3):
            peer, back = reader.peer(cfg, 13, owner, slot)
            assert reader.peer(cfg, 13, peer, back) == (owner, slot)
            yield peer

    path = shortest_path(*OWNERS, adjacent)
    assert len(path) - 1 == 77
    if archive:
        assert local.extract.extract(archive) == json.loads(
            gzip.decompress(local.singleton.ARCHIVE.read_bytes())
        )
        captured = {
            owner: [
                reader.row(archive, 13, owner, tag, 3).hex()
                for tag in ("gates", "external")
            ]
            for owner in path
        }
    else:
        captured = {
            int(k): v for k, v in json.loads(ARCHIVE_WITNESS.read_bytes()).items()
        }
    assert captured.keys() == set(path)

    endpoints = []
    for owner in path:
        gates, banks = (bytes.fromhex(s) for s in captured[owner])
        for slot, (gate, bank) in enumerate(zip(gates, banks, strict=True)):
            peer, back = reader.peer(cfg, 13, owner, slot)
            if peer not in captured or peer < owner:
                continue
            other_gates, other_banks = (bytes.fromhex(s) for s in captured[peer])
            assert (gate >> 4) == (other_gates[back] & 15)
            assert (gate & 15) == (other_gates[back] >> 4)
            assert bank & 15 == other_banks[back] & 15
            endpoints.append(((owner, gate & 15), (peer, gate >> 4)))
    return path, captured, endpoints


def incidence(owners, gateways, internal):
    lookup = {
        (owner, p): 12 * i + p for i, owner in enumerate(owners) for p in range(12)
    }
    contacts = [
        (lookup[(owner, p)], lookup[(owner, q)])
        for owner in owners
        for p, q in internal
    ]
    contacts.extend((lookup[a], lookup[b]) for a, b in gateways)
    by_port = {key: {} for key in range(len(lookup))}
    for idx, (a, b) in enumerate(contacts):
        by_port[a][b] = (idx, 1)
        by_port[b][a] = (idx, -1)
    edges = np.asarray(contacts)
    matrix = coo_matrix(
        (
            np.tile([-1.0, 1.0], len(edges)),
            (edges.ravel(), np.repeat(np.arange(len(edges)), 2)),
        ),
        shape=(len(lookup), len(edges)),
    ).tocsr()
    return matrix, by_port, lookup


def fields(returns, loads, boundary, neighbors):
    laplacian = boundary @ boundary.T
    currents, sourced = [], []
    for ports, neutral in zip(loads, returns, strict=True):
        side_fields, side_currents = [], []
        for port in ports:
            charge = np.zeros(laplacian.shape[0])
            charge[neutral], charge[port] = -1, 1
            voltage = np.r_[0.0, spsolve(laplacian[1:, 1:], charge[1:])]
            field = boundary.T @ voltage
            np.testing.assert_allclose(boundary @ field, charge, atol=TOL, rtol=0)
            assert np.max(abs(field)) <= FIELD_LIMIT + TOL
            route = shortest_path(neutral, int(port), neighbors.__getitem__)
            signed = np.zeros(len(field))
            for a, b in pairwise(route):
                edge, sign = neighbors[a][b]
                signed[edge] = sign
            np.testing.assert_array_equal(boundary @ signed, charge)
            side_fields.append(field)
            side_currents.append(signed)
        sourced.append(side_fields)
        currents.append(side_currents)
    return np.asarray(sourced), np.asarray(currents)


def connected(table):
    return table[1:, 1:] - table[:1, 1:] - table[1:, :1] + table[0, 0]


def bank(rng, readings, limit, signed=False):
    low = -limit if signed else 0
    span = limit - low
    assert np.min(readings) >= low - TOL and np.max(readings) <= limit + TOL
    probabilities = np.round(np.clip((readings - low) / span, 0.0, 1.0), 13)
    data = rng.binomial(SHOTS, probabilities)
    return data, low + span * data / SHOTS, radius(SHOTS, width=span)


def acquire(archive):
    cfg = json.loads(local.PROTOCOL.read_bytes())
    path, captured, gateways = enrollment(archive, cfg)
    boundary, neighbors, lookup = incidence(path, gateways, cfg["internal_seams"])
    loads = [[lookup[owner, p] for p in PORTS] for owner in OWNERS]
    neutrals = [lookup[owner, NEUTRAL] for owner in OWNERS]
    results = {}
    for key, returns in (
        ("common_return", [neutrals[0]] * 2),
        ("local_returns", neutrals),
    ):
        field, route_current = fields(returns, loads, boundary, neighbors)
        cross = field[0] @ field[1].T
        if key == "common_return":
            assert cross.min() > 0.1
        else:
            np.testing.assert_allclose(cross, 0, atol=TOL, rtol=0)
        field11 = field[0, :, None, :] + field[1, None, :, :]
        single = np.sum(field**2, axis=-1) / 2
        energy11 = np.sum(field11**2, axis=-1) / 2
        work11 = np.sum(
            (field[0, :, None, :] + field11) / 2 * route_current[1, None, :, :], axis=-1
        )
        work01 = np.sum(field[1] * route_current[1], axis=-1) / 2
        np.testing.assert_allclose(
            cross, energy11 - single[0, :, None] - single[1, None, :], atol=TOL, rtol=0
        )
        np.testing.assert_allclose(cross, work11 - work01, atol=TOL, rtol=0)
        np.testing.assert_allclose(connected(cross), 0, atol=TOL, rtol=0)
        controls = []
        for seed in SEEDS:
            rng = np.random.default_rng(seed)
            references = {}
            for name, known, limit, signed in (
                ("electric_polarity", [-1.0, -0.25, 0.0, 0.25, 1.0], FIELD_LIMIT, True),
                ("work_deflection", [-DRIVE, 0.0, DRIVE], ENERGY_LIMIT, True),
                ("terminal_deflection", [0.0, DRIVE, 1.0], ENERGY_LIMIT, False),
            ):
                known = np.asarray(known)
                reference, points, reference_error = bank(
                    rng, known, limit, signed=signed
                )
                assert np.all(abs(points - known) <= reference_error)
                references[name] = {
                    "prepared_values": known.tolist(),
                    "hits": reference.tolist(),
                    "error": reference_error,
                }
            field_count, field_read, field_err = bank(
                rng, field, FIELD_LIMIT, signed=True
            )
            a, b = field_read
            prediction = a @ b.T
            bound = (
                field_err
                * (np.abs(a).sum(axis=1)[:, None] + np.abs(b).sum(axis=1)[None, :])
                + field.shape[-1] * field_err**2
            )
            assert np.all(abs(prediction - cross) <= bound)
            banks = {}
            for mode in ("electric", "pair_debit"):
                drive = np.zeros((3, 3))
                if mode == "pair_debit":
                    drive[0, 0] = DRIVE
                single_count, singles, err = bank(rng, single, ENERGY_LIMIT)
                energy_count, terminal, _ = bank(rng, energy11 + drive, ENERGY_LIMIT)
                blank_count, blank, _ = bank(rng, np.array(0.0), ENERGY_LIMIT)
                held = terminal - singles[0, :, None] - singles[1, None, :] + blank
                work_counts, work, work_error = bank(
                    rng, work11, ENERGY_LIMIT, signed=True
                )
                neutral_count, neutral, _ = bank(rng, work01, ENERGY_LIMIT, signed=True)
                after = work - neutral[None, :]
                assert np.all(abs(held - cross - drive) <= 4 * err)
                assert np.all(abs(after - cross) <= 2 * work_error)
                assert np.all(abs(after - prediction) <= bound + 2 * work_error)
                if mode == "electric":
                    assert np.all(abs(held - prediction) <= bound + 4 * err)
                    if key == "common_return":
                        assert np.all(prediction - bound > 0)
                else:
                    assert held[0, 0] - prediction[0, 0] - bound[0, 0] - 4 * err > 0
                rectangles = connected(held)
                reconstructed = (
                    rectangles
                    + prediction[:1, 1:]
                    + prediction[1:, :1]
                    - prediction[1:, 1:]
                )
                combined_error = (
                    16 * err + bound[:1, 1:] + bound[1:, :1] + bound[1:, 1:]
                )
                assert np.all(
                    abs(reconstructed - cross[0, 0] - drive[0, 0]) <= combined_error
                )
                banks[mode] = {
                    "single_energy_hits": single_count.tolist(),
                    "paired_energy_hits": energy_count.tolist(),
                    "blank_energy_hits": int(blank_count),
                    "B_loading_work_hits_with_A": work_counts.tolist(),
                    "B_loading_work_hits_without_A": neutral_count.tolist(),
                    "terminal_connected": held.round(10).tolist(),
                    "terminal_connected_error": 4 * err,
                    "midpoint_connected": after.round(10).tolist(),
                    "midpoint_connected_error": 2 * work_error,
                    "four_placement_readings": rectangles.round(10).tolist(),
                    "active_pair_reconstructed": reconstructed.round(10).tolist(),
                    "active_pair_reconstructed_error": combined_error.round(
                        10
                    ).tolist(),
                    "four_placement_error": 16 * err,
                }
            controls.append(
                {
                    "seed": seed,
                    "independent_reference_banks": references,
                    "single_field_hits": field_count.tolist(),
                    "field_prediction": prediction.round(10).tolist(),
                    "field_prediction_error": bound.round(10).tolist(),
                    "banks": banks,
                }
            )
        results[key] = {
            "return_ports": returns,
            "predicted_exact_connected_electric": cross.round(10).tolist(),
            "stations": controls,
        }
    return captured, {
        "owners": path,
        "station_placement_ports": PORTS,
        "return_port": NEUTRAL,
        "native_gateways": gateways,
        "vertices": boundary.shape[0],
        "oriented_internal_edge_order_from_protocol": cfg["internal_seams"],
        "edges": boundary.shape[1],
        "protocol_sha256": digest(local.PROTOCOL),
        "formation_excerpt_sha256": digest(local.singleton.ARCHIVE),
        "design_sha256": digest(HERE / "DESIGN.md"),
        "starts_per_counter": SHOTS,
        "signed_field_limit": FIELD_LIMIT,
        "energy_limit": ENERGY_LIMIT,
        "planted_drive_debit": DRIVE,
        "calibrations": results,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--archive", type=Path)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    if args.write and not args.archive:
        parser.error("--write requires the authenticated formation archive")
    witness, result = acquire(args.archive)
    capture = json.dumps(witness, separators=(",", ":")) + "\n"
    data = (json.dumps(result, separators=(",", ":"), allow_nan=False) + "\n").encode()
    if args.write:
        ARCHIVE_WITNESS.write_text(capture)
        RECEIPT.write_bytes(gzip.compress(data, mtime=0))
    elif (
        ARCHIVE_WITNESS.read_text() != capture
        or gzip.decompress(RECEIPT.read_bytes()) != data
    ):
        raise SystemExit("The electric work replay differs from the committed records")
    print(
        "Verified the 77-hop enrollment and the complete electric and drive comparisons."
    )
    for mode, result in result["calibrations"].items():
        print(mode, result["predicted_exact_connected_electric"])


if __name__ == "__main__":
    main()
