"""Replay boson discriminators on matched 10M archive settings."""

import argparse
import gzip
from hashlib import sha256
import json
from math import log, sqrt
from pathlib import Path

import numpy as np
from scipy.linalg import expm

from model.candidate_laws.mamenas_visser import candidate as law
from model.experiments.mamenas_visser_defect_catalogue.particle_search import colour_and_nucleons
from model.experiments.mamenas_visser_family_measurements.particle_properties.bosons import (
    __main__ as bosons,
)
from model.experiments.mamenas_visser_formation.dynamic_slice import rotation

HERE = Path(__file__).resolve().parent
BRIDGES = HERE.parent / "lepton_search/bridge-line-read.json.gz"
SHOTS = 2**22
SEEDS = (20261130541, 20261130557)
PROB_ERROR = sqrt(log(2 * 8192 / 0.01) / (2 * SHOTS))


def counts(rng, probabilities):
    probs = np.maximum(0, np.round(probabilities, 13))
    np.testing.assert_allclose(probs.sum(), 1, atol=1e-11, rtol=0)
    return rng.multinomial(SHOTS, probs / probs.sum()).tolist()


def quadratures(rng, value):
    return [counts(rng, [(1 - part) / 2, (1 + part) / 2])[1]
            for part in (value.real, value.imag)]


def exchange(rng, turn):
    """Read the sign and both output sectors, before pooling any outcome."""
    labels = [(0, 0), (0, 1), (1, 0), (1, 1)]
    output = {}
    for a, b in labels:
        start = np.outer(np.eye(6)[3 * a], np.eye(6)[3 * b])
        retained, posted = [], []
        for sign in (1, -1):
            branch = (start + sign * start.T) / 2
            service = np.eye(6) if sign == 1 else turn
            rotated = service @ branch @ service.T
            retained.extend(float(np.linalg.norm(rotated[3*i:3*i+3, 3*j:3*j+3])**2)
                            for i, j in labels)
            # Original formation records a sign but applies separate services
            # to the input stocks, so their sector pair cannot change.
            posted.extend(float((i, j) == (a, b)) * np.linalg.norm(branch)**2
                          for i, j in labels)
        cross = labels.index((b, a))
        exchanged = retained[cross] + retained[cross + len(labels)]
        np.testing.assert_allclose(exchanged, 1.0 if a == b else .5, atol=1e-12, rtol=0)
        output[f"{a}{b}"] = {
            "retained": counts(rng, retained),
            "posted": counts(rng, posted),
        }
    return output


def angular(rng, clear_turn, direction):
    """Read the two triplet excitation lines in an isolated rotor clock."""
    phase, modes = np.linalg.eig(clear_turn.astype(complex))
    order = np.argsort(np.angle(phase))
    phases = np.angle(phase[order])
    np.testing.assert_allclose(phases, [phases[0], 0.0, -phases[0]], atol=2e-12, rtol=0)
    assert -np.pi < phases[0] < 0.0
    first, *excited = modes[:, order].T
    transverse = np.cross(direction, np.eye(3)[np.argmin(abs(direction))])
    transverse /= np.linalg.norm(transverse)
    rays = [*excited, transverse, np.cross(direction, transverse), direction]
    probabilities = [float(abs(np.vdot(direction, ray))**2) for ray in rays]
    np.testing.assert_allclose(sum(probabilities[:2]), 1 - abs(np.vdot(direction, first))**2,
                               atol=2e-12, rtol=0)
    assert sum(probabilities[:2]) >= 0.5 - 2e-12
    gaps = phases[1:] - phases[0]
    return {
        "clock_positive_phase_gaps": gaps.tolist(),
        "relative_phase_positive_X_Y": [quadratures(rng, np.exp(1j * g)) for g in gaps],
        "longitudinal_clicks_two_lines_two_supplied_transverse_and_one_axial": [
            counts(rng, [1 - p, p])[1] for p in probabilities
        ],
    }


def pair_receiver(rng, clear_prefixes):
    """Read pair references after applying the same recorded service to both arms."""
    stock = colour_and_nucleons.pair_modes()
    g1 = stock["g1"].reshape(3, 3)
    pulse = expm(-1j * np.pi * np.sqrt(2) * g1 / 4)
    phase_plate = np.diag([1j, -1j, 1])
    common = np.kron(clear_prefixes[-1], clear_prefixes[-1])
    transported = {name: common @ mode for name, mode in stock.items()}
    starts = {
        "native_trace": transported["trace"],
        "one_arm_scalar_control": common @ np.kron(phase_plate, np.eye(3)) @ stock["trace"],
        "native_colour_g3": transported["g3"],
        "internal_colour_control": common @ np.kron(pulse, pulse.conj()) @ stock["g3"],
    }
    records = {}
    for name, state in starts.items():
        probs = [abs(np.vdot(ray, state))**2 for ray in stock.values()]
        records[name] = counts(rng, probs)
    colour_slots = [list(stock).index(label) for label in ("g2", "g5", "g7")]
    assert records["native_trace"][0] == SHOTS
    assert sum(records["native_colour_g3"][i] for i in colour_slots) == 0
    assert sum(records["internal_colour_control"][i] for i in colour_slots) == SHOTS
    trace = stock["trace"]
    for word in clear_prefixes:
        np.testing.assert_allclose(np.kron(word, word) @ trace, trace, atol=2e-12, rtol=0)
    return {
        "pair_counts": records,
        "trace_vs_unturned_reference_positive_X_Y": [
            quadratures(rng, np.vdot(trace, np.kron(word, word) @ trace))
            for word in clear_prefixes
        ],
        "supplied_scalar_phase_0_4_positive_X_Y": quadratures(rng, np.exp(.4j)),
    }


def supplied_current(bank):
    scan = next(row for row in json.loads(bosons.gauge.SEAM.read_bytes())["results"]
                if row["source_squared_mismatch"] == .64)
    (gw, gy), _ = bosons.gauge.measured_coefficients(scan, True)
    _, channels = bosons.gauge.source_map(gw, gy, False)
    currents = bosons.matter_vertices(gw, gy, .5)
    settings = {name: (name, currents) for name in ("W+", "W-", "Z", "photon+")}
    settings["Z_no_vertex"] = ("Z", 0 * currents)
    settings["photon_reversed_hypercharge"] = (
        "photon+", bosons.matter_vertices(gw, gy, .5, reverse_y=True),
    )
    return {
        name: bosons.current_record(bank, bosons.absorption(channels[mode][0], absorber))
        for name, (mode, absorber) in settings.items()
    }


def run():
    archive = BRIDGES.read_bytes()
    templates = json.loads(gzip.decompress(archive))["cases"]
    axes = law.port_vectors()[0]
    experiments = []
    for row in templates:
        legs = row["legs"]
        turns = [rotation(*pair, setting) for pair, setting in
                 zip(legs, row["clipped_settings"], strict=True)]
        prefixes = [np.eye(3)]
        for turn in turns:
            prefixes.append(turn[:3, :3] @ prefixes[-1])
        word = prefixes[-1]
        np.testing.assert_allclose(word.T @ word, np.eye(3), atol=1e-12, rtol=0)
        np.testing.assert_allclose(np.linalg.det(word), 1, atol=1e-12, rtol=0)
        direction = axes[legs[-1][1]]
        direction = direction / np.linalg.norm(direction)
        readers = []
        for seed in SEEDS:
            rng = np.random.default_rng([seed, row["source_core_row"], *row["sweeps"]])
            readers.append({
                "charge_exchange_counts": exchange(rng, turns[0]),
                "first_gateway_clear_clock": angular(rng, turns[0][:3, :3], direction),
                "all_minus_clear_word_clock": angular(rng, word, direction),
                "all_minus_shared_clear_pair": pair_receiver(rng, prefixes[1:]),
            })
        experiments.append({key: row[key] for key in ("source_core_row", "sweeps", "legs",
                                                       "clipped_settings")} |
                           {"laboratories": readers})
    result = {
        "bridge_receipt_sha256": sha256(archive).hexdigest(),
        "seeds": SEEDS,
        "starts_per_arm": SHOTS,
        "simultaneous_probability_error_99": PROB_ERROR,
        "charge_counts_order": "SWAP plus then minus, each [00, 01, 10, 11]",
        "pair_counts_order": list(colour_and_nucleons.pair_modes()),
        "experiments": experiments,
        "supplied_currents_shots_per_quadrature": bosons.SHOTS,
        "supplied_currents_simultaneous_mean_error_99": bosons.MEAN_ERR,
        "supplied_currents": [supplied_current(bosons.Station(seed)) for seed in SEEDS],
    }
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    data = json.dumps(run(), allow_nan=False, separators=(",", ":")) + "\n"
    receipt = HERE / "results.json"
    if args.write:
        with receipt.open("x") as target:
            target.write(data)
    elif receipt.read_text() != data:
        raise SystemExit("Boson comparison records differ")
    print("Replayed nine archive setting words in two laboratories.")


if __name__ == "__main__":
    main()
