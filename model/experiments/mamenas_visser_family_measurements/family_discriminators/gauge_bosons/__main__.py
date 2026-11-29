"""Distinguish a live booking signal from coherent polarization delivered to a remote lab."""

import argparse
import hashlib
import json
from itertools import product
from pathlib import Path

import numpy as np

from model.candidate_laws.mamenas_visser import candidate as mv
from model.experiments.mamenas_visser_family_measurements.gauge_bosons import (
    __main__ as gauge,
)
from model.experiments.mamenas_visser_family_measurements.nucleons import sphere
from model.experiments.mamenas_visser_family_measurements.rest_mass import (
    __main__ as rest,
)
from model.experiments.mamenas_visser_defect_catalogue.particle_search.colour_and_nucleons import (
    pair_modes,
)

HERE = Path(__file__).resolve().parent
N = 2**28
BOUND = 65536
LOG = np.log(2 * BOUND / 0.01)
R = float(np.sqrt(LOG / (2 * N)))
SEEDS = (791161, 791167)
RAIL = gauge.RAILS[0]
EDGES = [tuple(sorted(e)) for e in zip(RAIL, RAIL[1:])]
GATES = [mv.seam_kraus(edge, np.sqrt(2.0))[0][:3, :3] for edge in EDGES]
I3 = np.eye(3, dtype=complex)
ALL = ("live", "stock_only", "payload_only", "archived", "real_hosts")
CHANNELS = ("photon", "W_signed_tags", "Z_vector_tag")
SIGNS = (0, 1)
PAULI = [np.array([[0, 1], [1, 0]]), np.array([[0, -1j], [1j, 0]]), np.diag([1, -1])]


def clamp(p):
    if p < -1e-10 or p > 1 + 1e-10:
        raise ArithmeticError("Invalid probability")
    return np.clip(p, 0, 1)


def draws(p, rng):
    p = np.asarray(p, dtype=float)
    if np.min(p) < -1e-11 or abs(p.sum() - 1.0) > 1e-10:
        raise ArithmeticError("Incomplete public or terminal outcomes")
    flat = np.maximum(p.ravel().round(13), 0)
    return rng.multinomial(N, flat / flat.sum()).reshape(p.shape)


def rotate(rho, u):
    return u @ rho @ u.conj().T


def negative_swap(a, b):
    return clamp((1 - np.trace(a @ b).real) / 2)


def branches(source, host):
    q = np.zeros((2, 2))
    p1 = negative_swap(source, host)
    for i in SIGNS:
        r = rotate(host, GATES[0]) if i else host
        p2 = negative_swap(r, host)
        q[i, :] = (p1 if i else 1 - p1) * np.array([1 - p2, p2])
    return q


def dark(host):
    return [
        float(clamp(1 - np.trace(host @ rotate(host, u)).real)) for u in (I3, GATES[1])
    ]


def infer(table):
    n = table.sum(axis=(0, 2))
    raw = table.sum(axis=0)
    cond = [
        None
        if m == 0
        else {
            "prob": float(raw[i, 1] / m),
            "trials": int(m),
            "radius": float(np.sqrt(LOG / (2 * m))),
        }
        for i, m in enumerate(n)
    ]
    return {
        "last_negative": float(n[1] / N),
        "dark": float(raw[:, 1].sum() / N),
        "conditioned": cond,
    }


def specimen_records(pair, host, setting, archived):
    """Execute both endpoint services on three delivered qutrits conditional on each public word."""
    public = [branches(v, host) for v in pair]
    if setting == "archived":
        fixed = np.zeros((2, 2))
        fixed[tuple(archived)] = 1
        public = [fixed, fixed]
    response = np.zeros((2, 2, 2, 2, 2))
    for i, j in product(SIGNS, repeat=2):
        u, v = (GATES[0] if i else I3), (GATES[1] if j else I3)
        # Native endpoint action on both sites of each booked edge, restricted
        # to the sharp sector. The middle site receives both turns.
        evolution = np.kron(I3, np.kron(v, v)) @ np.kron(np.kron(u, u), I3)
        near = rotate(pair[0], u)
        effects = [
            np.kron(a, np.kron(I3, b))
            for a, b in product((near, I3 - near), (host, I3 - host))
        ]
        for payload, rho in enumerate(pair):
            output = rotate(np.kron(rho, np.kron(host, host)), evolution)
            response[payload, i, j] = np.asarray(
                [clamp(np.trace(output @ ef).real) for ef in effects]
            ).reshape(2, 2)
    distributions = []
    for hidden in SIGNS:
        full = np.zeros((2, 2, 2, 2))
        for label in SIGNS:
            prior = 0.875 if label == hidden else 0.125
            payload = 0 if setting == "stock_only" else label
            booking = (
                (public[0] + public[1]) / 2
                if setting == "payload_only"
                else public[label]
            )
            full += prior * booking[:, :, None, None] * response[payload]
        distributions.append(full)
    return distributions


def live_read(pair, setting, archived, rng):
    host = np.diag([1.0, 0.0, 0.0]) if setting == "real_hosts" else pair[0]
    respons = dark(host)
    calibration = [int(draws([1 - p, p], rng)[1]) for p in respons]
    counts, reads = [], []
    for full in specimen_records(pair, host, setting, archived):
        observed = draws(full.sum(axis=2), rng)
        counts.append(observed.tolist())
        reads.append(infer(observed))
    dy = reads[1]["dark"] - reads[0]["dark"]
    db = reads[1]["last_negative"] - reads[0]["last_negative"]
    predicted = db * (calibration[1] - calibration[0]) / N
    residuals = []
    for b in SIGNS:
        a, c = (rr["conditioned"][b] for rr in reads)
        residuals.append(
            None
            if a is None or c is None
            else [c["prob"] - a["prob"], float(a["radius"] + c["radius"])]
        )
    return {
        "clamp_start_each": N,
        "clamp_dark": calibration,
        "public_and_blind_counts_by_input_first_last_dark": counts,
        "read": reads,
        "delta_last_negative": db,
        "delta_far_dark": dy,
        "from_independent_clamps": float(predicted),
        "conditioned_difference_and_radius": residuals,
    }


def ray(rho):
    values, axes = np.linalg.eigh(rho)
    if values[-1] < 1 - 1e-11:
        raise ArithmeticError("Expected a pure polarization calibration")
    v = axes[:, -1]
    pivot = v[np.argmax(abs(v))]
    return v * pivot.conjugate() / abs(pivot)


def bell_read(pair, rng):
    host = pair[0]
    v = np.column_stack([ray(rho) for rho in pair])
    if np.linalg.norm(v.conj().T @ v - np.eye(2)) > 1e-12:
        raise ArithmeticError("Logical reference rays must be orthogonal")
    tapes = (branches(pair[0], host) + branches(pair[1], host)) / 2
    ref = np.eye(2) / 2
    axes = [
        [np.outer(k, k.conj()) for k in np.linalg.eigh(op)[1].T[::-1]] for op in PAULI
    ]
    result = {}
    for arm in ("endpoint_only", "Z_measured_then_exchanged", "coherent_exchange"):
        tables = np.zeros((4, 2, 2, 2, 3))
        for i, j in product(SIGNS, repeat=2):
            a = GATES[0] if i else I3
            b = GATES[1] if j else I3
            reached = b @ a @ v
            kets = [np.kron(np.eye(2)[:, k], reached[:, k]) for k in SIGNS]
            vec = (kets[0] + kets[1]) / np.sqrt(2)
            if arm == "endpoint_only":
                rho = np.kron(ref, rotate(host, b))
            elif arm == "Z_measured_then_exchanged":
                rho = sum(np.outer(k, k.conj()) for k in kets) / 2
            else:
                rho = np.outer(vec, vec.conj())
            for axis, basis in enumerate(
                [*axes, axes[2]]
            ):  # distinct Z-admission cohort
                read = [reached @ p @ reached.conj().T for p in basis]
                read.append(I3 - read[0] - read[1])
                for k, h in product(SIGNS, range(3)):
                    p = np.trace(rho @ np.kron(basis[k], read[h])).real
                    tables[axis, i, j, k, h] = tapes[i, j] * clamp(p)
        samples = [draws(p, rng) for p in tables]
        marginal = [raw.sum(axis=(0, 1)) / N for raw in samples]
        corr = [float(x[0, 0] + x[1, 1] - x[0, 1] - x[1, 0]) for x in marginal[:3]]
        admission = float(marginal[3][:, :2].sum())
        fidelity = (admission + corr[0] - corr[1] + corr[2]) / 4
        result[arm] = {
            "basis_order": ["X", "Y", "Z", "independent Z admission"],
            "counts_first_last_reference_remote": [x.tolist() for x in samples],
            "correlations": corr,
            "admission": admission,
            "bell_fidelity": float(fidelity),
            "simultaneous_halfwidth": 1.75 * R,
            "equal_Z_outcome_unconditional": float(
                marginal[2][0, 0] + marginal[2][1, 1]
            ),
        }
    return result


def colour_read(rng):
    basis = pair_modes()
    names = [f"g{i}" for i in range(1, 9)]
    whole = [basis[k] for k in [*names, "trace"]]
    refs = [np.diag(row) for row in np.eye(3)]
    result = {}
    for name in names:
        state = np.outer(basis[name], basis[name].conj())
        arms = {}
        for arm, source in (("intact", state), ("dephased", np.diag(state.diagonal()))):
            terminal = [np.vdot(v, source @ v).real for v in whole]
            pair_counts = draws(terminal, rng)
            endpoints = []
            for local in gauge.marginals(source):
                banks = []
                for probe in refs:
                    p = [
                        negative_swap(local, local),
                        negative_swap(probe, probe),
                        negative_swap(local, probe),
                    ]
                    joint = np.array(
                        [
                            np.prod(
                                [
                                    pp if bit else 1 - pp
                                    for pp, bit in zip(p, bits, strict=True)
                                ]
                            )
                            for bits in product(SIGNS, repeat=3)
                        ]
                    ).reshape(2, 2, 2)
                    banks.append(draws(joint, rng).tolist())
                endpoints.append(banks)
            arms[arm] = {
                "swaps_endpoint_probe_aa_bb_ab": endpoints,
                "joint_mode_counts": pair_counts.tolist(),
            }
        result[name] = arms
    return result


def colour_classes(labs):
    signatures = {}
    for g in labs[0]["colour"]:
        readings = []
        for lab in labs:
            a = np.array(lab["colour"][g]["intact"]["swaps_endpoint_probe_aa_bb_ab"])
            readings.append(a[:, :, :, :, 1].sum(axis=(2, 3)) / N)
        signatures[g] = np.array(readings)
    neighbours = {
        g: sorted(h for h, y in signatures.items() if np.max(abs(x - y)) <= 2 * R)
        for g, x in signatures.items()
    }
    if not all(
        neighbours[h] == members for members in neighbours.values() for h in members
    ):
        raise ValueError("Class comparison is inconclusive")
    return sorted(set(tuple(v) for v in neighbours.values()))


def run():
    raw = sphere.EXCERPT.read_bytes()
    excerpt = json.loads(raw)
    tape = sphere.steps(excerpt)
    frozen = [
        int(next(sign for _, _, e, sign in tape[:30] if e == edge) < 0)
        for edge in EDGES
    ]
    clock = json.loads((rest.HERE / "results.json").read_bytes())
    if hashlib.sha256(raw).hexdigest() != clock["source_sha256"]:
        raise ArithmeticError("Source hash differs from the clock calibration")
    templates = gauge.tags()
    labs = []
    for seed, bits in zip(SEEDS, clock["clock_bits"], strict=True):
        hits = np.flatnonzero(bits)[:2]
        rng = np.random.default_rng(seed)
        tests = {
            label: {arm: live_read(templates[label], arm, frozen, rng) for arm in ALL}
            for label in CHANNELS
        }
        bell = bell_read(templates["photon"], rng)
        colour = colour_read(rng)
        monitors = {}
        for label in CHANNELS:
            monitors[label] = {}
            for arm in ALL:
                pair = templates[label]
                host = np.diag([1.0, 0.0, 0.0]) if arm == "real_hosts" else pair[0]
                monitors[label][arm] = [
                    draws(row, rng).tolist()
                    for row in specimen_records(pair, host, arm, frozen)
                ]
        labs.append(
            {
                "seed": seed,
                "accepted_opportunities": (1 + hits).tolist(),
                "clock_prefix": bits[: hits[-1] + 1],
                "source_interventions": tests,
                "bell": bell,
                "colour": colour,
                "joint_monitor_source_first_last_nearopposite_fardark": monitors,
            }
        )
    return {
        "schema": "oph.mv.live-gauge-records.v1",
        "source_sha256": clock["source_sha256"],
        "level": 13,
        "cell": 0,
        "rail": list(RAIL),
        "ordered_service_edges": list(map(list, EDGES)),
        "archived_clamp_bits": frozen,
        "shots": N,
        "simultaneous_radius": R,
        "simultaneous_confidence": 0.99,
        "checks": {
            "conditional_tape": "Each terminal measurement depends only on its own last booking.",
            "bell_convention": "F=(admission + XX - YY + ZZ)/4, remote outputs plus/minus/outside.",
            "source_purity": "Single-tag launch: AA and BB positive; all AB and terminal outcomes retained.",
        },
        "colour_classes_measured": [list(x) for x in colour_classes(labs)],
        "labs": labs,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true")
    parser.add_argument("--verify-archive", type=Path)
    opt = parser.parse_args()
    if opt.verify_archive and sphere.extract(opt.verify_archive) != json.loads(
        sphere.EXCERPT.read_bytes()
    ):
        raise SystemExit("The source excerpt differs from the mounted archive")
    result = run()
    saved = HERE / "results.json"
    encoded = json.dumps(result, separators=(",", ":"), ensure_ascii=False) + "\n"
    if opt.check:
        if saved.read_text() != encoded:
            raise SystemExit("Live gauge receiver histories differ.")
        print("Both live gauge receiver banks reproduced exactly.")
    else:
        saved.write_text(encoded)
        print(saved)


if __name__ == "__main__":
    main()
