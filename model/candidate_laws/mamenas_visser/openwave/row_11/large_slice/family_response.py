"""Search for a native three-component response on an observer's own twelve ports."""

import argparse
from hashlib import sha256
import json
from math import log, sqrt
from pathlib import Path

import numpy as np

from model.candidate_laws.mamenas_visser import candidate as law
from model.experiments.mamenas_visser_formation import dynamic_slice as sim

from .family_band_readout import BIT_TABLE, CENSUS, HERE, incidence_bands
from .sector_scan.__main__ import read_inputs


RESULT = HERE / "family-response.json"
REPETITIONS = 65536
ANGLE = np.pi / 3
STATIONS = (602201, 602202)
BATCH = 2048


def source_support(histogram, axes, opposite):
    # Six antipodal lines. Every triple of distinct lines spans three-space.
    representative = np.flatnonzero(np.arange(12) < opposite)
    gram = axes[representative] @ axes[representative].T
    np.testing.assert_allclose(abs(gram - np.eye(6)), (1 - np.eye(6)) / sqrt(5), atol=1e-13)
    support = {}
    for sector in (0, 1):
        forbidden = BIT_TABLE != sector
        lines = (forbidden[:, representative] | forbidden[:, opposite[representative]]).sum(axis=1)
        dimension = np.maximum(3 - lines, 0)
        support[str(sector)] = [int(histogram[dimension == k].sum()) for k in range(4)]
    return support


def enroll(top, words, radius, opposite, clicks):
    core = np.flatnonzero(top.distance <= radius)
    rows = np.flatnonzero((words[core] == 0) | (words[core] == 4095))
    sites = core[rows]
    peers = top.neighbors[sites]
    back = top.reverse_slots[sites]
    live = opposite[top.ports[sites]] != top.ports[peers, back]
    np.testing.assert_array_equal(live.sum(axis=1), np.ones(len(sites)))
    slots = live.argmax(axis=1)
    local = top.ports[sites, slots]
    peer = peers[np.arange(len(sites)), slots]
    peer_slots = back[np.arange(len(sites)), slots]
    remote = top.ports[peer, peer_slots]
    # The two other (antipodal) external turns are the identity at every count.
    base = int(top.meta["address_base"])

    def address(i):
        return base + int.from_bytes(top.address_suffixes[i], "big")

    sector = (words[sites] != 0).astype(int)
    peer_known = top.distance[peer] <= radius
    unlike = peer_known & (((words[peer] >> remote) & 1) != sector)
    panels = []
    for kind in (0, 1):
        candidates = np.flatnonzero(unlike & (sector == kind))
        order = np.lexsort((rows[candidates], top.distance[sites[candidates]]))
        for i in candidates[order[:2]]:
            owner, neighbor = address(sites[i]), address(peer[i])
            p, q = int(local[i]), int(remote[i])
            panels.append(
                dict(
                    row=int(rows[i]),
                    distance=int(top.distance[sites[i]]),
                    sector=kind,
                    owner=str(owner),
                    peer=str(neighbor),
                    port=p,
                    local_slot=int(slots[i]),
                    peer_port=q,
                    forward_ports=[p, q] if owner < neighbor else [q, p],
                    forward_slot=int(slots[i] if owner < neighbor else peer_slots[i]),
                )
            )
    mask = 4095 ^ (1 << local.astype(int))
    silent = {}
    for sweep, records in clicks.items():
        outside = records[rows] & mask[:, None]
        totals = BIT_TABLE[outside].sum(axis=(0, 2)).astype(int)
        silent[str(sweep)] = totals.tolist()
    if silent["1"] != [0, 0]:
        raise ValueError("Unturned uniform-source ports fired on the first sweep")
    return panels, {
        "uniform_cells": len(sites),
        "other_port_reads_per_station": int(11 * len(sites)),
        "clicks_on_eleven_other_ports": silent,
        "internal_peer_unlike_live_exit_by_sector": [
            int(np.sum(unlike & (sector == k))) for k in (0, 1)
        ],
    }


def turn_table(sector, p, q):
    i = 3 * sector
    matrices = np.stack([sim.rotation(p, q, n)[i : i + 3, i : i + 3] for n in range(9)])
    if np.any(matrices.imag):
        raise ValueError("Registered sharp-sector service has left the real frame")
    return matrices.real


def post(stocks, p, q, uniforms, turns):
    left, right = stocks[..., p, :], stocks[..., q, :]
    dot = np.sum(left * right, axis=-1)
    signs = uniforms < np.clip((1 - dot**2) / 2, 0, 1)[..., None]
    count = signs.sum(axis=-1)
    matrices = turns[count]
    left_new = (matrices @ left[..., None])[..., 0]
    right_new = (matrices @ right[..., None])[..., 0]
    stocks[..., p, :], stocks[..., q, :] = left_new, right_new
    return signs


def external_post(stocks, site, uniforms, turns):
    # Opposite sharp-sector contact has exactly fair signs under every launch.
    counts = (uniforms < 0.5).sum(axis=-1)
    p = site["port"]
    stocks[..., p, :] = (turns[counts] @ stocks[..., p, :, None])[..., 0]


def native_prefix(site, clicks, internal, external, before_sweep=1000, banks=None):
    draw = sim.wide_draws(202)
    owner = int(site["owner"])
    low = min(owner, int(site["peer"]))
    record = np.tile([1.0, 0.0, 0.0], (12, 1))
    start_final = None
    for sweep in range(1000):
        if sweep + 1 == before_sweep:
            start_final = record.copy()
        order = range(30) if sweep % 2 == 0 else reversed(range(30))
        for index in order:
            u = draw(sweep, sim.INTERNAL, index, (owner,), 8)[0]
            signs = post(record, *law.LABELLING[index], u, internal[index])
            if banks and sweep + 1 in banks:
                assert np.packbits(signs, bitorder="little")[0] == banks[sweep + 1][index]
        u = draw(sweep, sim.EXTERNAL, site["forward_slot"], (low,), 8)[0]
        external_post(record, site, u, external)
        if banks and sweep + 1 in banks:
            assert (
                np.packbits(u < 0.5, bitorder="little")[0] == banks[sweep + 1][30 + site["local_slot"]]
            )
        if sweep + 1 in clicks:
            u = draw(sweep, sim.READER, 0, (owner,), 24).reshape(2, 12)
            bits = (u < (1 - record[:, 0] ** 2)) @ (1 << np.arange(12))
            np.testing.assert_array_equal(bits, clicks[sweep + 1])
    return start_final


def launch_arms(start, basis):
    # Six arms. For each of three incident fields reverse its preparation angle.
    angles = np.vstack((ANGLE * basis.T, -ANGLE * basis.T))
    launched = np.tile(start, (6, 1, 1))
    x, y = start[:, 0], start[:, 1]
    launched[:, :, 0] = np.cos(angles) * x - np.sin(angles) * y
    launched[:, :, 1] = np.sin(angles) * x + np.cos(angles) * y
    return launched


def measure_response(start, basis, site, internal, external, seed, error):
    launched = launch_arms(start, basis)
    rng = np.random.default_rng(np.random.SeedSequence([seed, site["row"]]))
    counts = np.zeros((6, 12), dtype=np.int64)
    for offset in range(0, REPETITIONS, BATCH):
        n = min(BATCH, REPETITIONS - offset)
        records = np.broadcast_to(launched, (n, 6, 12, 3)).copy()
        for j in reversed(range(30)):
            post(records, *law.LABELLING[j], rng.random((n, 1, 8)), internal[j])
        external_post(records, site, rng.random((n, 1, 8)), external)
        counts += np.count_nonzero(rng.random((n, 1, 12)) < 1 - records[:, :, :, 0] ** 2, axis=0)
    response = (counts[:3] - counts[3:]).T / (2 * REPETITIONS)
    selected = basis.T @ response
    singular = np.linalg.svd(selected, compute_uv=False)
    outside = np.linalg.norm(response - basis @ selected, ord=2)
    return {
        "click_counts_plus_then_minus": counts.tolist(),
        "selected_band_singular_values": np.round(singular, 8).tolist(),
        "off_band_operator_norm": round(float(outside), 8),
        "three_independent_projected_responses": bool(singular[-1] > error),
        "response_outside_selected_band": bool(outside > error),
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("topology", "words", "clicks_1", "clicks_1000"):
        parser.add_argument(name, type=Path)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    run = json.loads((HERE / "aws_1000_sweep_run.json").read_bytes())["summary"]
    census = json.loads(CENSUS.read_bytes())
    top, words, hist = read_inputs(args.topology, args.words, run)
    clicks = {}
    for s, path in [(1, args.clicks_1), (1000, args.clicks_1000)]:
        payload = path.read_bytes()
        if sha256(payload).hexdigest() != census["click_sweep_sha256"][str(s)]:
            raise ValueError("Reader sweep differs from the original enrolled archive")
        clicks[s] = np.frombuffer(payload, dtype="<u2").reshape(-1, 2)
    axes = law.port_vectors()[0]
    basis = axes / np.linalg.norm(axes, axis=0)
    np.testing.assert_allclose(basis @ basis.T, incidence_bands()[0]["3"], atol=1e-13)
    unit = axes / np.linalg.norm(axes, axis=1)[:, None]
    opposite = np.argmax(np.all(axes[:, None] == -axes[None, :], axis=2), axis=1)
    panels, control = enroll(top, words, run["radius"], opposite, clicks)
    if len(panels) != 4:
        raise ValueError("Enrollment requires two verified sites in each sector")
    # Each trial's +/- half difference has range width one. Bound every
    # entry and then its 12 by 3 operator norm, simultaneously for all sites.
    entries = len(panels) * len(STATIONS) * 12 * 3
    error = 6 * sqrt(log(2 * entries / 0.01) / (2 * REPETITIONS))
    for site in panels:
        sector = site["sector"]
        internal = [turn_table(sector, p, q) for p, q in law.LABELLING]
        external = turn_table(sector, *site["forward_ports"])
        readouts = {s: c[site["row"]] for s, c in clicks.items()}
        start = native_prefix(site, readouts, internal, external)
        site["stations"] = [
            measure_response(start, basis, site, internal, external, seed, error) for seed in STATIONS
        ]
    report = {
        "source": census["source"],
        "topology_digest": run["topology_digest"],
        "sector_sha256": census["words_sha256"],
        "click_sha256": census["click_sweep_sha256"],
        "core_owners": census["core_owners"],
        "sector_0_1_support_by_dimension_0_through_3": source_support(hist, unit, opposite),
        "uniform_cell_archive_control": control,
        "verified_original_endpoint_bits": 2 * 2 * 12 * len(panels),
        "signed_launch_angle_radians_per_normalized_coefficient": ANGLE,
        "shots_per_arm_station": REPETITIONS,
        "simultaneous_99_operator_error": round(error, 8),
        "station_seeds": list(STATIONS),
        "panels": panels,
    }
    if args.write:
        RESULT.write_text(json.dumps(report, indent=2, allow_nan=False) + "\n")
    elif json.loads(RESULT.read_bytes()) != report:
        raise ValueError("Family response differs from the deposited measurement")
    print(report["sector_0_1_support_by_dimension_0_through_3"], control, error)
    for s in panels:
        print(
            s["row"],
            [
                (lab["selected_band_singular_values"][-1], lab["off_band_operator_norm"])
                for lab in s["stations"]
            ],
        )


if __name__ == "__main__":
    main()
