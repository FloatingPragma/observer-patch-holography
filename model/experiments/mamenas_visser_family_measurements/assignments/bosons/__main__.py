"""Tomograph two booked seams at one relay and measure signed curvature on the committed cell."""
from __future__ import annotations

import argparse
import json
import re
from pathlib import Path

import numpy as np
from scipy.linalg import block_diag, expm

from model.candidate_laws.mamenas_visser import candidate as mv
from model.executable_model import carrier
from model.experiments.mamenas_visser.__main__ import overlap_records, rank_one
from model.experiments.mamenas_visser_defect_catalogue.particle_search.colour_and_nucleons import pair_modes

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[4]
FILE = HERE / "results.json"
CORES = ROOT / "Lean/ObserverPatchHolography/CoreAxioms.lean"
CLOCK = ROOT / "model/experiments/mamenas_visser/clock_records.json"
ROUTE = "model/experiments/mamenas_visser_family_measurements/gauge_bosons/mass/results.json"
SEEDS = (984451, 984453)
SHOTS = 2**27
STOCK_SHOTS = 2**20
LIMIT = 4096
EPS = float(np.sqrt(np.log(2 * LIMIT / .01) / (2 * SHOTS)))
EDGES = ((0, 1), (0, 5))
MODES = [f"g{i}" for i in range(1, 9)]
BASIS = np.array([pair_modes()[name].reshape(3, 3) for name in ["trace", *MODES]])
ANTISYMMETRIC = (1, 4, 6)
PULSE = 0.36


def bank(rng, p):
    return int(rng.binomial(SHOTS, np.clip(np.round(p, 14), 0., 1.)))


def stock(a, b, rng):
    outcome = overlap_records(a, b, rng, STOCK_SHOTS, alpha=.01 / LIMIT)
    return {"plus_AA_BB_AB": [v["yes"] for v in outcome["swap_records"].values()],
            "frozen_phi": outcome["phi_estimate"]}


def probes():
    axes = np.eye(3, dtype=complex)
    kets = list(axes)
    for a, b in ((0, 1), (0, 2), (1, 2)):
        for phase in (1., 1j):
            kets.append((axes[a] + phase * axes[b]) / np.sqrt(2))
    return np.array([np.outer(v, v.conj()) for v in kets])


PROBES = probes()
FRAME = np.einsum("pij,aji->pa", PROBES, BASIS).real
DUAL = np.linalg.inv(FRAME)
PROCESS_ERR = float(9 * np.linalg.norm(DUAL, 2)**2 * EPS)


def tomography(gate, rng):
    outputs = gate @ PROBES @ gate.conj().T
    chances = np.einsum("imn,jnm->ij", PROBES, outputs).real
    raw = np.array([[bank(rng, p) for p in row] for row in chances])
    fitted = DUAL @ (raw / SHOTS) @ DUAL.T
    return raw.tolist(), fitted[1:, 1:]


def family_witness(fitted, baseline):
    stacked = np.vstack([r - baseline for r in fitted])
    smallest = float(np.linalg.svd(stacked, compute_uv=False)[-1])
    err = 2 * np.sqrt(2) * PROCESS_ERR
    lower = max(0., smallest - err)
    return {"smallest_singular_value": smallest, "simultaneous_interval": [lower, smallest + err],
            "min_mean_pure_projector_escape_lower_bound": lower**2 / 6}


def colour_cross(fitted):
    table = {}
    for i, name in enumerate(MODES):
        outside = [j for j in range(8) if (j in ANTISYMMETRIC) != (i in ANTISYMMETRIC)]
        gain = max(float(np.linalg.norm(r[outside, i])) for r in fitted)
        table[name] = {"opposite_subspace_amplitude": gain,
                       "interval": [max(0., gain - PROCESS_ERR), min(1., gain + PROCESS_ERR)]}
    return table


def triplet_experiment(rng):
    calibration = stock(rank_one([1., 0., 0.]), mv.SECTORS[0] / 3, rng)
    s = np.sqrt(calibration["frozen_phi"])
    native = [mv.seam_kraus(edge, s)[0][:3, :3] for edge in EDGES]
    angles = [float(np.arccos(np.clip((np.trace(u).real - 1) / 2, -1., 1.))) for u in native]
    pauli = [np.array([[0., 1.], [1., 0.]]), np.array([[0., -1j], [1j, 0.]])]
    doublet = [block_diag(expm(1j * a * p), 1.) for a, p in zip(angles, pauli, strict=True)]
    # The supplied complex colour plates have the same three eigenphases as the native turns.
    fixed = np.random.default_rng(9034)
    colour = []
    for angle in angles:
        basis, _ = np.linalg.qr(fixed.normal(size=(3, 3)) + 1j * fixed.normal(size=(3, 3)))
        colour.append((basis * np.exp(1j * angle * np.array([-1, 0, 1]))) @ basis.conj().T)
    common_banks, identity = tomography(np.eye(3), rng)
    sets = {}
    for name, pair in (("native", native), ("supplied_doublet_singlet", doublet), ("supplied_complex_colour", colour)):
        trials = [tomography(u, rng) for u in pair]
        fits = [x[1] for x in trials]
        # Independent checks of the 2+1 candidate's fixed line and its predeclared analyzer.
        spectator_return = [bank(rng, abs(u[2, 2])**2) for u in pair]
        sets[name] = {"bank_counts_by_gate_effect_source": [x[0] for x in trials],
                      "spectator_return": spectator_return, "common_fixed_line": family_witness(fits, identity),
                      "crossing_by_colour": colour_cross(fits)}
    return {"stock": calibration, "booked_edges_at_relay_0": EDGES, "single_gate_angles": angles,
            "identity_control_banks": common_banks, "menus": sets}


def incidence():
    block = CORES.read_text().split("def orientedFaces :", 1)[1].split("/--", 1)[0]
    faces = [tuple(int(i) for i in t) for t in re.findall(r"\((\d+), (\d+), (\d+)\)", block)]
    edges = sorted({tuple(sorted((u, v))) for a, b, c in faces for u, v in ((a, b), (b, c), (c, a))})
    mapping = carrier.isomorphism(edges, carrier.CELL_SEAMS)
    if len(faces) != 20 or len(edges) != 30 or mapping is None:
        raise ValueError("Committed faces do not give the booked carrier up to a common relabelling")
    d = np.zeros((30, 12), int)
    c = np.zeros((20, 30), int)
    for i, (a, b) in enumerate(edges):
        d[i, a], d[i, b] = -1, 1
    for f, (a, b, z) in enumerate(faces):
        for u, v in ((a, b), (b, z), (z, a)):
            c[f, edges.index(tuple(sorted((u, v))))] = 1 if u < v else -1
    if np.any(c @ d) or np.any(c.sum(axis=0)) or np.linalg.matrix_rank(c) != 19:
        raise ValueError("Incidence violates the committed oriented boundary identities")
    return faces, edges, mapping, d, c


def phase_bank(rng, phasor):
    counts = [bank(rng, (1 + z) / 2) for z in (phasor.real, phasor.imag)]
    vector = 2 * np.array(counts) / SHOTS - 1
    phase = float(np.arctan2(vector[1], vector[0]))
    err = float(np.arcsin(2 * np.sqrt(2) * EPS / np.linalg.norm(vector)))
    return {"quadrature_yes": counts, "angle": phase, "interval": [phase - err, phase + err]}


def face_experiment(rng):
    faces, edges, mapping, d, c = incidence()
    # Repeated preparations share this public adaptive history. The six-level port analyzer is supplied.
    axis = np.arange(12)
    stocks = [rank_one([np.cos(.29 * p), np.sin(.29 * p), 0.]) for p in axis]
    bookings = []
    for edge in carrier.CELL_SEAMS:
        a, b = edge
        reading = stock(stocks[a], stocks[b], rng)
        k = mv.seam_kraus(edge, np.sqrt(reading["frozen_phi"]))
        stocks[a], stocks[b] = mv.channel(k, stocks[a]), mv.channel(k, stocks[b])
        bookings.append(reading)
    effect = rank_one([1., 0., 0.])
    p = np.array([mv.probability(stocks[native], effect) for native in mapping])
    port_banks = [bank(rng, chance) for chance in p]
    v = np.array(port_banks) / SHOTS
    # Read the endpoint populations independently at every seam. Face closure is not imposed on these counts.
    endpoints = np.array([[bank(rng, p[a]), bank(rng, p[b])] for a, b in edges])
    edge_gradients = (endpoints[:, 1] - endpoints[:, 0]) / SHOTS
    gradients = c @ edge_gradients
    # phi on each seam is symmetric even when booking the reversed ordered gate would change its action.
    examples = {}
    for ordered in ((0, 1), (0, 5)):
        a, b = ordered
        examples[str(ordered)] = [stock(stocks[a], stocks[b], rng), stock(stocks[b], stocks[a], rng)]
    chi = .22 * np.sin(2 * np.pi * np.arange(12) / 12)
    flux = np.zeros(30)
    flux[edges.index((0, 1))] = PULSE
    menus = {}
    for label, port, field in (("gradient", v, 0 * flux), ("supplied_link_flux", v, flux),
                               ("recharted_link_flux", v + chi, flux)):
        angles = d @ port + field
        phases = np.exp(1j * angles)
        edge_read = [phase_bank(rng, z) for z in phases]
        face_read = []
        prediction = c @ np.array([b["angle"] for b in edge_read])
        error = abs(c) @ np.array([(b["interval"][1] - b["interval"][0]) / 2 for b in edge_read])
        for index, row in enumerate(c):
            # The analyser transports a phase reference around the three actual oriented contacts.
            out = np.prod(phases[row == 1]) * np.prod(phases[row == -1].conj())
            seen = phase_bank(rng, out)
            lo, hi = seen["interval"]
            compatible = max(lo, prediction[index] - error[index]) <= min(hi, prediction[index] + error[index])
            face_read.append({**seen, "forecast_from_edges": float(prediction[index]),
                              "forecast_radius": float(error[index]), "compatible": bool(compatible)})
        flux_read = np.array([a["angle"] for a in face_read])
        flux_error = np.array([(a["interval"][1] - a["interval"][0]) / 2 for a in face_read])
        induced = c.T @ flux_read
        edge_err = abs(c.T) @ flux_error
        selected = edges.index((0, 1))
        menus[label] = {
            "edge_phase_banks": edge_read, "held_face_phase_banks": face_read,
            "variational_current_from_face_counts": induced.tolist(),
            "source_edge_current_interval": [float(induced[selected] - edge_err[selected]),
                                             float(induced[selected] + edge_err[selected])],
            "max_port_divergence_of_variational_current": float(np.max(abs(d.T @ induced))),
        }
    return {"native_booking_sweep": bookings, "port_population_counts_lean_order": port_banks,
            "independent_endpoint_counts": endpoints.tolist(), "endpoint_gradient_curl": gradients.tolist(),
            "joint99_curl_allowance": 6 * EPS, "reverse_swap_checks": examples,
            "native_port_at_each_lean_port": mapping, "oriented_faces_lean": faces, "lean_edges": edges,
            "face_incidence_rank": int(np.linalg.matrix_rank(c)), "gradient_rank": int(np.linalg.matrix_rank(d)),
            "link_pulse_lean_edge": [0, 1], "link_pulse_radians": PULSE, "link_menus": menus}


def routed_gaps():
    records = json.loads((ROOT / ROUTE).read_text())
    rows = []
    for lab in records["labs"]:
        meshes = {r["arm"]: r for r in lab["rows"] if r["mesh"] == 128}
        routed, lifted = meshes["routed"], meshes["lifted"]
        names = ["photon+", "photon-", *MODES, "W+", "W-", "Z"]
        channels = {name: {
            "routed_held_rest_rad_per_tick": routed["fits"][name]["held_rest"],
            "routed_held_rest_Z_scale_GeV": routed["Z_anchored_rest_GeV"][name],
            "lifted_held_rest_rad_per_tick": lifted["fits"][name]["held_rest"],
        } for name in names}
        rows.append({"archived_reader_clock_seed": lab["clock_seed"], "channels": channels})
    return {"source": ROUTE, "mesh": 128, "circumference": records["circumference"],
            "coverage": records["simultaneous_detector_coverage_at_least"],
            "apparatus": "Supplied periodic transverse field with breaking map and spatial transport",
            "readers": rows}


def run():
    tapes = json.loads(CLOCK.read_text())["specimens"]
    readers = []
    for seed, tape in zip(SEEDS, tapes, strict=True):
        bits = tape["traveller_accepted_bits"]
        idx = next(t for t, bit in enumerate(bits, 1) if bit)
        prefix = bits[:idx]
        if prefix[-1] != 1 or sum(prefix) != 1:
            raise ValueError("Relay appointment requires the first accepted clock bit")
        rng = np.random.default_rng(seed)
        readers.append({"seed": seed, "clock_seed": tape["interval_echo_seed"],
                        "first_accepted_opportunity": idx, "accepted_history_to_appointment": prefix,
                        "triplet": triplet_experiment(rng),
                        "cell": face_experiment(rng)})
    # Each tomography, endpoint, quadrature and SWAP trial table has its own bank.
    count = 2 * (7 * 81 + 6 + 3 + 30 * 3 + 12 + 60 + 4 * 3 + 3 * (30 + 20) * 2)
    if count > LIMIT:
        raise ValueError("Joint confidence budget exceeded")
    return {"schema": "oph.mv.boson_assignment_relay.v1", "shots_per_binary_det": SHOTS,
            "shots_per_swap_bank": STOCK_SHOTS, "raw_banks": count, "maximum_bounds": LIMIT,
            "joint_error_probability": .01, "binomial_hoeffding_radius": EPS,
            "one_process_spectral_error": PROCESS_ERR,
            "analyzer_basis": ["I/sqrt(3)", *MODES],
            "preparations_and_effects": "coordinate 0,1,2 then equal real and +i pairs (0,1),(0,2),(1,2)",
            "readers": readers, "prior_propagating_field_gaps": routed_gaps()}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    group = parser.add_mutually_exclusive_group(required=True)
    group.add_argument("--write", action="store_true")
    group.add_argument("--check", action="store_true")
    args = parser.parse_args()
    new = json.dumps(run(), indent=2, allow_nan=False) + "\n"
    if args.write:
        FILE.write_text(new)
    elif json.loads(new) != json.loads(FILE.read_text()):
        raise SystemExit("Boson relay receipt differs")
    else:
        print("Boson relay receipt reproduced")


if __name__ == "__main__":
    main()
