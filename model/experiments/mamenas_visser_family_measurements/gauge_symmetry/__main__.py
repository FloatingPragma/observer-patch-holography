"""Resolve the icosahedral port responses and read their effect on calibrated triplets."""

import argparse
import json
from itertools import combinations
from pathlib import Path

import numpy as np
from scipy.linalg import block_diag
from scipy.stats import binomtest

from model.candidate_laws.mamenas_visser import candidate as mv
from model.executable_model import cell, rotations

HERE = Path(__file__).resolve().parent
EDGE = (0, 1)
SHOTS = 2**20
ALPHA = 0.01 / 96  # individual three-outcome spin means, two labs and 4 panels
PHI_FILE = HERE.parent / "sphere_effort/seam_spectrum.json"
I3 = np.eye(3)
I6 = np.eye(6)


def current(setting):
    v, w = mv.port_vectors()
    charges = np.array([np.outer(x, x) / 2 - I3 * (x @ x) / 6 + I3 / 12 for x in v])
    if setting == "registered":
        return np.array(mv.generators(v, w))
    if setting == "traceless":
        charges -= I3 / 12
    return np.array(mv.generators(v, w, charges))


def actions():
    v, w = mv.port_vectors()
    out = []
    for turn in rotations():
        p = np.array(turn)
        a, b = [np.linalg.lstsq(x, x[p], rcond=None)[0].T for x in (v, w)]
        if (
            max(
                np.linalg.norm(a @ a.T - I3),
                np.linalg.norm(b @ b.T - I3),
                abs(np.linalg.det(a) - 1),
                abs(np.linalg.det(b) - 1),
            )
            > 1e-11
        ):
            raise ArithmeticError("invalid frame transport")
        out.append((p, a, b))
    return out


def characters(turns):
    golden = (1 + np.sqrt(5)) / 2
    traces = np.array([3, -1, 0, golden, 1 - golden])
    rows = []
    for tr in traces:
        same = [(p, a, b) for p, a, b in turns if abs(np.trace(a) - tr) < 1e-11]
        samples = np.array(
            [
                [
                    sum(p == np.arange(12)),
                    np.trace(a),
                    np.trace(b),
                    (np.trace(a) ** 2 + np.trace(a @ a)) / 2 - 1,
                ]
                for p, a, b in same
            ]
        )
        if np.max(abs(samples - samples[0])) > 1e-10:
            raise ArithmeticError("class characters depend on representative")
        rows.append(
            {
                "size": len(same),
                "fixed_addresses": int(samples[0, 0]),
                "characters_port_3_3prime_5": samples[0].tolist(),
            }
        )
    # Test each A5 character against the port action. Their dimensions exhaust it.
    table = np.array([r["characters_port_3_3prime_5"] for r in rows])
    weights = np.array([r["size"] for r in rows]) / 60
    irr = np.column_stack((np.ones(5), table[:, 1:]))
    return {
        "classes": rows,
        "multiplicity_1_3_3prime_5": (irr.T @ (weights * table[:, 0])).tolist(),
        "character_orthogonality_error": np.linalg.norm(
            irr.T @ (weights[:, None] * irr) - np.eye(4)
        ),
    }


def real_rows(matrices):
    flat = np.reshape(matrices, (len(matrices), -1))
    return np.column_stack((flat.real, flat.imag))


def rank(matrices):
    return int(np.linalg.matrix_rank(real_rows(matrices), tol=1e-9))


def public_generators(ds):
    # Blockwise additive scalar phases drop out of an observed P_k instrument.
    out = ds.copy()
    for b in (slice(0, 3), slice(3, 6)):
        out[:, b, b] -= np.trace(out[:, b, b], axis1=1, axis2=2)[:, None, None] * I3 / 3
    return out


def current_ranks(ds, turns):
    comm = [a @ b - b @ a for a, b in combinations(ds, 2)]
    rows = real_rows(ds)
    projected = real_rows(comm) @ np.linalg.pinv(rows) @ rows
    covariance = 0.0
    for p, a, b in turns:
        frame = block_diag(a, b)
        covariance = max(covariance, np.max(abs((frame @ ds @ frame.T) - ds[p])))
    antipodes = np.argmin(mv.port_vectors()[0] @ mv.port_vectors()[0].T, axis=1)
    pairs = [(ds[i], ds[j]) for i, j in enumerate(antipodes) if i < j]
    gammas = [(ds[a] + ds[b]) / 2 for a, b in cell().seams]
    return {
        "port_rank": rank(ds),
        "seam_linear_rank": rank(gammas),
        "sector_conditioned_rank": rank(public_generators(ds)),
        "bracket_rank": rank(comm),
        "antipodal_odd_rank": rank([a - b for a, b in pairs]),
        "antipodal_even_rank": rank([a + b for a, b in pairs]),
        "bracket_span_residual": np.max(abs(projected - real_rows(comm))),
        "covariance_residual_all_720": covariance,
        "central_sum_relative_to_iP0": np.linalg.norm(
            ds.sum(axis=0) - 1j * mv.SECTORS[0]
        ),
        "central_sum_norm": np.linalg.norm(ds.sum(axis=0)),
    }


def spin_panel(ds, booked, sector, rng):
    pair = mv.seam_terms(*(ds[i] for i in EDGE))
    unitary = mv.seam_unitary(pair, booked)
    ks = mv.kraus(unitary)
    block = slice(sector * 3, sector * 3 + 3)
    rows = []
    for initial in I3:
        launch = np.zeros((6, 6), dtype=complex)
        launch[block, block] = np.outer(initial, initial)
        final = mv.channel(ks, launch)[block, block]
        for a, b in ((0, 1), (1, 2), (2, 0)):
            plus = (I3[a] + 1j * I3[b]) / np.sqrt(2)
            minus = plus.conj()
            prob = [np.vdot(x, final @ x).real for x in (plus, minus)]
            p = np.maximum([*prob, 1 - sum(prob)], 0)
            h = rng.multinomial(SHOTS, p / p.sum())
            avg = (h[0] - h[1]) / SHOTS
            radius = np.sqrt(2 * np.log(2 / ALPHA) / SHOTS)
            rows.append(
                {
                    "linear_launch": int(np.argmax(initial)),
                    "ordered_circular_axes": [a, b],
                    "plus_minus_other": h.tolist(),
                    "circular_mean": avg,
                    "joint_interval": [max(-1.0, avg - radius), min(1.0, avg + radius)],
                }
            )
    return rows


def gauge_phase_control(full, traceless):
    largest = 0.0
    shifts = []
    for edge in cell().seams:
        for s in (0.0, 0.7, np.sqrt(2)):
            base, zero = [
                mv.kraus(mv.seam_unitary(mv.seam_terms(*(d[i] for i in edge)), s))
                for d in (full, traceless)
            ]
            phase = np.exp(-1j * mv.THETA * s / 12)
            largest = max(
                largest,
                np.linalg.norm(base[0] - phase * zero[0]),
                np.linalg.norm(base[1] - zero[1]),
            )
            shifts.append(-mv.THETA * s / 12)
    return {
        "tested_seams": 30,
        "bookings": [0, 0.7, np.sqrt(2)],
        "max_phase_adjusted_kraus_discrepancy": largest,
        "largest_branch_phase_abs": max(map(abs, shifts)),
    }


def run():
    turns = actions()
    currents = {k: current(k) for k in ("registered", "paper", "traceless")}
    stock = json.loads(PHI_FILE.read_bytes())["results"][3]
    phi = stock["stock_booking"]["phi_estimate"]
    r = np.random.default_rng(926112)
    labs = []
    for _ in range(2):
        axes = {}
        for k in ("registered", "paper"):
            axes[k] = [spin_panel(currents[k], np.sqrt(phi), s, r) for s in (0, 1)]
        # Actual first-port address records from independently sampled, uniformly
        # populated sharp single-address preparations. The comparison permutes
        # the second reader's address labels by the declared proper recharting.
        h = [r.multinomial(SHOTS, [1 / 12] * 12) for turn in turns]
        same = [
            int(bank[p == np.arange(12)].sum())
            for bank, (p, _, _) in zip(h, turns, strict=True)
        ]
        proper_return = []
        for cl in characters(turns)["classes"]:
            signature = cl["characters_port_3_3prime_5"][1]
            ids = [
                i
                for i, (_, a, _) in enumerate(turns)
                if abs(np.trace(a) - signature) < 1e-9
            ]
            clicks = sum(same[i] for i in ids)
            n = SHOTS * len(ids)
            ci = binomtest(clicks, n).proportion_ci(confidence_level=0.999)
            proper_return.append(
                {
                    "same_address": clicks,
                    "enrolled": n,
                    "class_size": len(ids),
                    "joint_99pct_for_10_address_rates": [ci.low, ci.high],
                }
            )
        labs.append(
            {
                "spin_panels": axes,
                "uniform_address_counts_by_proper_turn": [b.tolist() for b in h],
                "fixed_address_returns": proper_return,
            }
        )
    return {
        "schema": "oph.mv.gauge_symmetry.v1",
        "edge": EDGE,
        "booked_squared_contrast": phi,
        "shots_per_bank": SHOTS,
        "spin_intervals_joint_at_least": 0.99,
        "address_law": "sharp port word is reread, then compared in two relabelled charts",
        "carrier": characters(turns),
        "current_menu": {k: current_ranks(d, turns) for k, d in currents.items()},
        "central_phase_control": gauge_phase_control(
            currents["paper"], currents["traceless"]
        ),
        "labs": labs,
    }


def stable(v):
    if isinstance(v, dict):
        return {k: stable(a) for k, a in v.items()}
    if isinstance(v, (tuple, list)):
        return [stable(a) for a in v]
    if isinstance(v, float):
        return 0.0 if abs(v) < 5e-13 else round(v, 12)
    return v


if __name__ == "__main__":
    a = argparse.ArgumentParser(description=__doc__)
    a.add_argument("--check", action="store_true")
    arg = a.parse_args()
    body = json.dumps(stable(run()), indent=2, allow_nan=False) + "\n"
    target = HERE / "results.json"
    if arg.check:
        if target.read_text() != body:
            raise SystemExit("Gauge and carrier records differ")
        print("Reproduced all carrier, current and spin records.")
    else:
        target.write_text(body)
