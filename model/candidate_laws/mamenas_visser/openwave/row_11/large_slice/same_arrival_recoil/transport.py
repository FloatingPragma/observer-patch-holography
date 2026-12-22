"""Compare the original singleton's orbital at the end of two held contacts."""

import argparse
from itertools import product
import json
from math import log, sqrt
from pathlib import Path

import numpy as np

from model.experiments.mamenas_visser_formation.reference import X, Y

from ..recoil_search import measure as recoil


HERE = Path(__file__).resolve().parent
SHOTS = 2**20
SEEDS = (2026113623, 2026113629)
TOL = 2e-13
SIGNS = (1, -1)
EVENTS = ("no_mark_at_receiver", "arrived_with_transported_orbital", "arrived_orthogonal")
ARMS = ("retained", "fresh", "cut")
held = recoil.held


def archived_stock(topology, row, arrays, owner, port, node, draw):
    sector = (int(arrays["words"][row]) >> port) & 1
    stock = (Y if sector else X).astype(complex)
    for sweep, banks in enumerate(arrays["sign_banks"][:, row]):
        order = range(30) if sweep % 2 == 0 else range(29, -1, -1)
        for seam in order:
            a, b = held.law.LABELLING[seam]
            if port in (a, b):
                stock = held.sim.rotation(a, b, int(held.POPCOUNT[banks[seam]])) @ stock
        for slot, p in enumerate(topology.ports[node]):
            if p == port:
                _, _, pair = held.gateway(topology, node, slot)
                stock = held.sim.rotation(*pair, int(held.POPCOUNT[banks[30 + slot]])) @ stock
        thresholds = draw(sweep, held.sim.READER, 0, (owner,), 24).reshape(2, 12)[:, port]
        probability = np.clip(1 - abs(stock[3 * sector])**2, 0, 1)
        np.testing.assert_array_equal(
            thresholds < probability, (arrays["click_words"][sweep, row] >> port) & 1
        )
    np.testing.assert_allclose(np.vdot(stock, stock), 1., atol=TOL, rtol=0)
    return stock


def fresh_contact(wave, sites, sign, drive):
    # Fresh copies compare the same endpoint stocks. Only the subsequent
    # block-diagonal turn acts on the returned product, so its tag never moves.
    weight = np.vdot(wave, wave).real
    if weight == 0:
        return wave
    overlap = np.vdot(wave, wave.swapaxes(*sites)).real / weight
    probability = np.clip((1 + sign * overlap) / 2, 0, 1)
    if sign < 0:
        wave = recoil.turn(wave, sites, drive)
    return sqrt(probability) * wave


def joint_record(stocks, drives, arm):
    initial = np.einsum("a,b,c->abc", *stocks)
    if arm == "cut":
        words = [(0, sign) for sign in SIGNS]
    else:
        words = list(product(SIGNS, repeat=2))
    probabilities = []
    for word in words:
        wave = initial
        turns = [drive if sign < 0 else np.eye(6) for sign, drive in zip(word, drives)]
        for i, sign in enumerate(word):
            if sign == 0:
                continue
            contact = fresh_contact if arm == "fresh" else recoil.contact
            wave = contact(wave, (i, i + 1), sign, drives[i])
        arriving = wave[:3, :3, 3:]
        far_weight = np.vdot(arriving, arriving).real
        target = (turns[1] @ turns[0] @ stocks[0])[3:]
        keep = np.linalg.norm(arriving @ target.conj())**2
        miss = np.vdot(wave, wave).real - far_weight
        np.testing.assert_allclose(far_weight, 1 / 16 if arm == "retained" else 0, atol=TOL, rtol=0)
        np.testing.assert_allclose(keep, far_weight, atol=TOL, rtol=0)
        probabilities.append([miss, keep, far_weight - keep])
    probabilities = np.asarray(probabilities)
    np.testing.assert_allclose(probabilities.sum(), 1, atol=TOL, rtol=0)
    return words, probabilities


def run(record, topology_path):
    source, paths, excluded = recoil.archived_paths(record, topology_path)
    topology = held.Topology.load(topology_path)
    owners = {owner: node for node, owner in enumerate(topology.owners)}
    stations = [np.random.default_rng(seed) for seed in SEEDS]
    draw = held.sim.wide_draws(202)
    records = []
    with record.open("rb") as stream:
        archive = held.RecordArchive(stream)
        arrays = {name: archive.map_array(name) for name in archive.layouts}
        core = np.flatnonzero(topology.distance <= archive.metadata["radius"])
        index = dict(zip(core, range(len(core)), strict=True))
        for path, cases, mark in paths:
            stocks = []
            for owner, port in path:
                owner = int(owner)
                node = owners[owner]
                stocks.append(archived_stock(topology, index[node], arrays, owner, port, node, draw))
            np.testing.assert_allclose(stocks[0], mark, atol=TOL, rtol=0)
            for stock, inaccessible in zip(stocks, (slice(3), slice(3, None), slice(3, None))):
                np.testing.assert_allclose(stock[inaccessible], 0., atol=TOL, rtol=0)
            drives = [held.sim.rotation(*case) for case in cases]
            arms = {}
            for arm in ARMS:
                words, probabilities = joint_record(stocks, drives, arm)
                weights = np.clip(probabilities.ravel(), 0., None)
                counts = [
                    rng.multinomial(SHOTS, weights / weights.sum()).reshape(probabilities.shape).tolist()
                    for rng in stations
                ]
                arms[arm] = {"words": words, "counts": counts}
            records.append({"path": path, "drive_cases": cases, "arms": arms})
    coordinates = len(paths) * len(SEEDS) * (len(EVENTS) * (4 + 4 + 2) + 1)
    radius = sqrt(log(2 * coordinates / .01) / (2 * SHOTS))
    arrived = [
        int(np.asarray(bank)[:, 1].sum()) / SHOTS
        for path in records for bank in path["arms"]["retained"]["counts"]
    ]
    return {
        "schema": "oph.mamenas-visser.lss202.original-stock-transport.v1",
        "source": source,
        "excluded_sources": dict(excluded),
        "verified_historical_detector_bits": 3 * len(paths) * source["sweeps"] * 2,
        "shots_per_station_arm_path": SHOTS,
        "seeds": SEEDS,
        "events": EVENTS,
        "simultaneous_count_coordinates": coordinates,
        "simultaneous_99_count_radius_per_original_start": radius,
        "retained_arrival_interval_99": [min(arrived) - radius, max(arrived) + radius],
        "records": records,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("records", type=Path)
    parser.add_argument("topology", type=Path)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    result = run(args.records, args.topology)
    payload = json.dumps(result, separators=(",", ":"), allow_nan=False) + "\n"
    receipt = HERE / "transport.json"
    if args.write:
        receipt.write_text(payload)
    elif receipt.read_text() != payload:
        raise SystemExit("Original-stock transport receipt differs")
    print(len(result["records"]), "paths and",
          result["verified_historical_detector_bits"], "archived detector bits")


if __name__ == "__main__":
    main()
