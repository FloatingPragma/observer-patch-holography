"""Three-line energy read on matched copies of the first archived center cut."""

import argparse
import json
import math
from pathlib import Path

import numpy as np

from model.candidate_laws.mamenas_visser import candidate as law
from model.candidate_laws.mamenas_visser.openwave.clock_readout import angle_read, signed_error
from model.candidate_laws.mamenas_visser.openwave.row_02.acquisition import (
    analyzers,
    histogram,
    mode_frame,
    projector,
)

from .center_clock import decode
from .center_front import first_internal
from .dynamic_slice import READER, rotation, wide_draws
from .lss202_geometry.topology import Topology
from .lss202_records import RecordArchive


RECEIPT = Path(__file__).with_suffix(".json")
SEEDS = (230729, 230743)
SHOTS = 2**24
FAMILY = 256
LEVELS = np.arange(3)


def cut(records, topology, owner):
    layout = Topology.load(topology)
    home = layout.owners.index(owner)
    slot = list(layout.ports[home]).index(10)
    peer = int(layout.neighbors[home, slot])
    reverse = int(layout.reverse_slots[home, slot])
    endpoints = [(owner, 10, slot), (layout.owners[peer], int(layout.ports[peer, reverse]), reverse)]
    pair = tuple(port for _, port, _ in sorted(endpoints))
    draws = wide_draws(202)
    reads = []
    with records.open("rb") as stream:
        archive = RecordArchive(stream)
        for address, port, gateway in endpoints:
            row = archive.owner_row(address)
            banks = archive.map_array("sign_banks")[0, row]
            stocks, sectors = first_internal(banks, archive.map_array("words")[row])
            sector = int(sectors[port])
            pre = stocks[port]
            bank = int(banks[30 + gateway])
            post = rotation(*pair, bank.bit_count()) @ pre
            click_words = archive.map_array("click_words")[0, row]
            clicks = ((click_words >> port) & 1).astype(int)
            uniforms = draws(0, READER, 0, (address,), 24).reshape(2, 12)[:, port]
            np.testing.assert_array_equal(clicks, uniforms < 1 - abs(post[3 * sector])**2)
            reads.append((sector, pre, post, bank, clicks.tolist()))
    if reads[0][3] != reads[1][3] or reads[0][3].bit_count() < 4:
        raise ValueError("The enrolled first-cut gateway must share a saturated bank")
    return pair, reads


def energy_frame(pair, sector, turn):
    axial, circular = mode_frame(pair, sector, math.sqrt(2))
    modes = np.column_stack((axial, circular, circular.conj()))
    matrix = modes.conj().T @ turn @ modes
    np.testing.assert_allclose(matrix, np.diag(np.diag(matrix)), atol=2e-13, rtol=0)
    phase = -np.angle(np.diag(matrix))
    order = np.argsort(phase)
    gap = float(phase[order][1] - phase[order][0])
    if gap <= 0:
        raise ValueError("The commissioned first-cut energy reference must resolve a positive gap")
    np.testing.assert_allclose(phase[order] - phase[order][0], gap * LEVELS, atol=2e-13, rtol=0)
    return modes[:, order], gap


def phase_bank(rng, modes, turn):
    ground, middle = modes[:, :2].T
    read = turn @ ((ground + middle) / math.sqrt(2))
    rho = projector(read)
    banks = {
        key: histogram(rng, [law.probability(rho, effect) for effect in analyzers(ground, middle, key)], SHOTS)
        for key in ("X", "Y")
    }
    lo, hi = sorted(map(abs, angle_read(banks, FAMILY)))
    return {"banks": banks, "gap_interval_99": [lo, hi]}


def count_bank(rng, probabilities, delta_levels, gap_interval):
    probabilities = np.maximum(probabilities, 0)
    np.testing.assert_allclose(probabilities.sum(), 1.0, atol=2e-13, rtol=0)
    hits = rng.multinomial(SHOTS, probabilities.ravel() / probabilities.sum()).reshape(probabilities.shape)
    estimate = float(np.sum(hits * delta_levels) / SHOTS)
    radius = float(np.max(abs(delta_levels))) * signed_error(SHOTS, FAMILY)
    ends = [(estimate + sign * radius) * gap for sign in (-1, 1) for gap in gap_interval]
    return {"counts": hits.tolist(), "gain_interval_99": [min(ends), max(ends)]}


def cold_receiver(ray, modes, turn):
    ground = modes[:, 0]
    separate = np.outer(abs(modes.conj().T @ ray)**2, np.array([1., 0., 0.]))
    pair = np.outer(ray, ground)
    # Retain both outputs of one supplied sign comparison with an optional
    # saturated turn. Both endpoints use the same commissioned reference.
    branches = ((pair + pair.T) / 2, turn @ ((pair - pair.T) / 2) @ turn.T)
    retained = np.array([abs(modes.conj().T @ branch @ modes.conj())**2 for branch in branches])
    weights = LEVELS[:, None] + LEVELS[None, :]
    incoming = np.bincount(weights.ravel(), weights=separate.ravel())
    outgoing = np.bincount(weights.ravel(), weights=retained.sum(axis=0).ravel())
    np.testing.assert_allclose(outgoing, incoming, atol=2e-13, rtol=0)
    return separate, retained


def analyze(records, topology):
    clock = decode(records, topology)
    pair, reads = cut(records, topology, int(clock["owner"]))
    turn = rotation(*pair, 4)
    results = []
    for index, (sector, pre, post, bank, clicks) in enumerate(reads):
        modes, gap = energy_frame(pair, sector, turn)
        before, after = [abs(modes.conj().T @ ray)**2 for ray in (pre, post)]
        np.testing.assert_allclose(before, after, atol=2e-13, rtol=0)
        separate, retained = cold_receiver(post, modes, turn)
        gain = float(gap * np.sum(retained * LEVELS[None, :]))
        if gain <= 0:
            raise ValueError("The retained receiver must distinguish a supplied energetic stock")
        labs = []
        for seed in SEEDS:
            rng = np.random.default_rng(seed + index)
            phase = phase_bank(rng, modes, turn)
            interval = phase["gap_interval_99"]
            assert interval[0] < gap < interval[1]
            level_change = LEVELS[None, :] - LEVELS[:, None]
            native = count_bank(rng, np.outer(before, after), level_change, interval)
            kept = count_bank(rng, retained, LEVELS[None, :], interval)
            split = count_bank(rng, separate, LEVELS[None, :], interval)
            assert native["gain_interval_99"][0] < 0 < native["gain_interval_99"][1]
            assert kept["gain_interval_99"][0] < gain < kept["gain_interval_99"][1]
            labs.append({"seed": seed + index, "phase": phase, "native": native,
                         "retained_cold_receiver": kept, "separate_cold_receiver": split})
        results.append({
            "endpoint": ("center", "peer")[index],
            "sector": sector,
            "first_bank": bank,
            "archived_detector_bits": clicks,
            "native_clock_gap": gap,
            "native_before_level_probabilities": before.tolist(),
            "native_after_level_probabilities": after.tolist(),
            "native_mean_energy_gain": 0.,
            "commissioned_receiver_gain": gain,
            "separate_receiver_gain": 0.,
            "observer_banks": labs,
        })
    return {
        "owner": clock["owner"],
        "topology_digest": clock["topology_digest"],
        "source_array_hashes": clock["source_array_hashes"],
        "sweep": 1,
        "center_reference_visits": clock["clock_port_reference_visits_by_sweep"][0],
        "ordered_gateway": list(pair),
        "shots_per_bank": SHOTS,
        "units": "radians per full local reference exposure",
        "scope": "projective energy meters on fresh copies; a separately supplied retained cold receiver",
        "endpoints": results,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("records", type=Path)
    parser.add_argument("topology", type=Path)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()

    def rounded(value):
        return float(f"{float(value):.11g}")

    result = json.loads(json.dumps(analyze(args.records, args.topology)), parse_float=rounded)
    if args.write:
        RECEIPT.write_text(json.dumps(result, indent=2, allow_nan=False) + "\n")
    elif result != json.loads(RECEIPT.read_text()):
        raise ValueError("The first-cut energy receipts changed")
    print("Verified both first-cut endpoint energy meters and the retained cold-receiver control.")


if __name__ == "__main__":
    main()
