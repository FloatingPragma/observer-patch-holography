"""Time balance and stored work of the retained native comparison at rest."""

import argparse
import itertools
import json
import math
from pathlib import Path

import numpy as np

from ..instrument import MESH, loaded_source, mass, source
from . import bench, storage

HERE = Path(__file__).resolve().parent
N = 8


def gauge_hand(rng, rho, frame):
    data = {}
    for c in (1, 2):
        sub = frame[:, [0, c, 3 - c]]
        bins = storage.hand(rng, rho, sub, 1)
        z = complex(*[(a - b) / bench.SHOTS for a, b, d, refused in bins])
        data[str(c)] = {"counts_XY": bins, "z": z}
    return data


def retained(joint):
    identity = np.eye(9)
    projectors = [(identity + sign * storage.SWAP) / 2 for sign in (1, -1)]
    return sum(p @ joint @ p for p in projectors)


def orders(rng, rho, frame, word, mu, perm):
    # The calendar, source directions and all candidate storage standards are
    # fixed independently of the standing frequency measured on this source.
    s = frame[:, perm.index(2)]
    blank = np.outer(s, s.conj())
    V = frame @ np.diag(np.exp(-1j * mu * bench.LEVELS[list(perm)])) @ frame.conj().T
    material = np.linalg.matrix_power(word, MESH)
    both = np.kron(material, V)
    joint = np.kron(rho, blank)
    early = retained(both @ joint @ both.conj().T)
    late = both @ retained(joint) @ both.conj().T
    out = [
        gauge_hand(rng, np.trace(x.reshape(3, 3, 3, 3), axis1=0, axis2=2), frame)
        for x in (early, late)
    ]
    error = 2 * math.sqrt(2 * bench.LOG / bench.SHOTS)
    discrepancies = []
    for s in ("1", "2"):
        dz = out[0][s]["z"] - out[1][s]["z"]
        discrepancies.extend((abs(dz.real), abs(dz.imag)))
        for arm in out:
            del arm[s]["z"]
    return {
        "orders": out,
        "max_quadrature_disagreement": max(discrepancies),
        "same_within_joint_error": bool(max(discrepancies) <= error),
    }


def cold_release(rng, raw, frame):
    # Native sign projection with both signs retained is exactly a fair random
    # swap. After a first transfer the source and following fresh stores are cold.
    weights = abs(frame.conj().T @ raw) ** 2
    probs = []
    for step in range(N):
        probs.extend(weights[:2] / 2 ** (step + 1))
    probs.extend(weights[:2] / 2**N)
    probs.append(weights[2])
    bins = bench.histogram(rng, probs, bench.SHOTS)["draws"]
    # Positions: first N stores, residual at source, all sites cold. Read stored
    # axial or positive counts separately; the lowest carries no excess.
    seen = np.asarray(bins[:-3]).reshape(N, 2).sum(axis=0) / bench.SHOTS
    tail = np.asarray(bins[-3:-1]) / bench.SHOTS
    return {
        "first_store_axial_positive_then_residual_axial_positive_all_cold": bins,
        "stored_ordinal_excess": float(seen @ [1, 2]),
        "remaining_ordinal_excess": float(tail @ [1, 2]),
        "inclusive_ordinal_excess": float((seen + tail) @ [1, 2]),
    }


def run():
    ex, optical, _, _ = loaded_source()
    original = json.loads((HERE.parent / "results.json").read_bytes())
    labs = []
    for idx, seed in enumerate((372041, 372042)):
        rng = np.random.default_rng(seed)
        optical_cal = {}
        for q in mass.PORTS:
            data = original["labs"][idx]["ports"][str(q)]["redecoded_optical"]
            values = [
                v["finite_mass"] for k, v in data.items() if k.startswith("moving/")
            ]
            interval = [max(x[0] for x in values), min(x[1] for x in values)]
            optical_cal[str(q)] = interval
        panel = {}
        for port in mass.PORTS:
            u, raw, frame, _, _ = source(ex, port, optical["contrast"])
            rho = np.outer(raw, raw.conj())
            rows = {}
            for q, bounds in optical_cal.items():
                for perm in itertools.permutations(range(3)):
                    name = q + "/" + "".join(str(k) for k in perm)
                    rows[name] = orders(rng, rho, frame, u, sum(bounds) / 2, perm)
            matches = [k for k, v in rows.items() if v["same_within_joint_error"]]
            photo = optical_cal[str(port)]
            energy = sum(photo) / 2
            gap = -MESH * np.angle((frame[:, 1].conj() @ u @ frame[:, 1]))
            w = abs(frame[:, 1].conj() @ raw) ** 2
            # A second lift with the same positive-to-axial gap and the same
            # full-word unitary. Both choices order lowest < axial < upper.
            lift = np.array([gap, 2 * gap, 0.0])
            alias = lift + np.array([math.tau * MESH, math.tau * MESH, 0.0])
            evolution_change = max(
                abs(np.exp(-1j * alias / MESH) - np.exp(-1j * lift / MESH))
            )
            panel[str(port)] = {
                "optical_clock_order_matches": matches,
                "readings": rows,
                "retained_cold_store": cold_release(rng, raw, frame),
                "principal_source_excess_above_cold": float(gap),
                "same_word_lift_excess_above_cold": float(
                    gap + math.tau * MESH * (1 - w)
                ),
                "maximum_word_phase_change": float(evolution_change),
                "independent_optical_rung": energy,
            }
        labs.append({"optically_calibrated_standards": optical_cal, "ports": panel})
    return {
        "schema": "mv.rest.word-time-balance.v1",
        "source_sha256": optical["cell_excerpt_sha256"],
        "shots": bench.SHOTS,
        "swaps_per_cold_release": N,
        "seeds": [372041, 372042],
        "two_arm_quadrature_difference_radius": 2
        * math.sqrt(2 * bench.LOG / bench.SHOTS),
        "claim_domain": "Retained native comparison outputs; common word time; native material bath at the same occupied sector. Independent energy spacing is calibrated on a translated optical guide.",
        "labs": labs,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    mode = parser.add_mutually_exclusive_group(required=True)
    mode.add_argument("--write", action="store_true")
    mode.add_argument("--check", action="store_true")
    args = parser.parse_args()
    path = HERE / "time-balance.json"
    data = json.dumps(run(), indent=1, allow_nan=False) + "\n"
    if args.write:
        path.write_text(data)
    elif path.read_text() != data:
        raise SystemExit("Time balance records changed.")
    else:
        print("Reproduced exchange order, work and calibrated optical controls.")


if __name__ == "__main__":
    main()
