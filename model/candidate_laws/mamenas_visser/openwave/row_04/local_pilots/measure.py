"""Marginal calibration of an arbitrary paired channel with a tracial peer."""
import argparse
import json
import math
from pathlib import Path

import numpy as np

from model.candidate_laws.mamenas_visser import candidate as law
from model.candidate_laws.mamenas_visser.openwave.row_04.endpoint_witness.measure import (
    EDGES, FOURIER, OCCUPIED, phase_gate, setting_phase,
)
from model.candidate_laws.mamenas_visser.openwave.row_04.independent_release.channel import reference_turn


HERE = Path(__file__).resolve().parent
RAYS = (np.ones((3, 3)) + 3*np.eye(3)) / np.sqrt(18)
SHOTS = 2**36
SEEDS = (740853, 740867)


def local_success(action, target, site, vector, peer):
    inputs = np.kron(vector[:, None], peer) if site == 0 else np.kron(peer, vector[:, None])
    # Columns are equally weighted members of the spectator ensemble.
    out = (action @ inputs).reshape(6, 6, -1)
    selected = np.tensordot((target @ vector).conj(), out, axes=(0, site))
    return np.linalg.norm(selected)**2 / peer.shape[1]


def run():
    bases = {"overlapping": RAYS, "Z": np.eye(3), "F": FOURIER}
    blind = np.eye(9)
    blind[4, 4] = -1     # flips |1,1> in the input coordinates of the two qutrits
    tables = []
    randoms = [np.random.default_rng(seed) for seed in SEEDS]
    for edge in EDGES:
        for active in (False, True):
            s = np.sqrt(2) if active else 0.
            native = law.pair_kraus(law.seam_kraus(edge, s))[0][:, OCCUPIED]
            target = reference_turn(edge, active)[:, :3]
            arms = [("native", native, np.eye(3)),
                    ("smooth", phase_gate(setting_phase(s)) @ native, np.eye(3)),
                    ("reflection", phase_gate(np.pi) @ native, np.eye(3)),
                    ("rank_one_peer", native @ blind, np.eye(3)[:, :1])]
            row = {"edge": list(edge), "active": active, "arms": {}}
            for kind, action, peer in arms:
                shots = {}
                for name, frame in bases.items():
                    probs = np.array([[local_success(action, target, site, v, peer) for v in frame.T]
                                      for site in (0, 1)]).round(12)
                    if probs.min() < 0 or probs.max() > 1:
                        raise ArithmeticError("local output detector")
                    shots[name] = {"probabilities": probs.tolist(), "stations": [
                        rng.binomial(SHOTS, probs).tolist() for rng in randoms]}
                row["arms"][kind] = shots
            ray = np.array([1., 1., 0.]) / np.sqrt(2)
            pair = np.kron(ray, ray)
            target_pair = np.kron(target @ ray, target @ ray)
            bad_return = abs(np.vdot(target_pair, native @ blind @ pair))**2
            if abs(bad_return - .25) > 1e-12:
                raise ArithmeticError("rank-deficient-peer counterexample")
            tables.append(row)
    banks = 2*len(tables)*12
    epsilon = -math.expm1(math.log(.01 / banks) / SHOTS)
    allowance = 2 * 150 * 9 * math.sqrt(4*epsilon)
    return {"schema": "mv.ow04.local_marginal_pilots.v1",
            "source_and_calibration": "zero quadrupole, occupied triplets, external single-register turn and tracial peer",
            "sampling": "seeded multinomial-equivalent binary draws from calculated probabilities",
            "shots_per_bank": SHOTS, "station_seeds": SEEDS, "native_complementary_banks": banks,
            "joint_family_alpha": .01, "simultaneous_miss_upper": epsilon,
            "two_copy_allowance_150": allowance, "conditional_home_lower": 1 - allowance,
            "conditional_host_upper": 2/3 + allowance, "deficient_peer_counterexample_joint_return": .25,
            "settings": tables}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    data = json.dumps(run(), separators=(",", ":"), allow_nan=False) + "\n"
    target = HERE / "results.json"
    if args.write:
        target.write_text(data)
    elif target.read_text() != data:
        raise SystemExit("Marginal-pilot calibration differs")
    print("Reproduced all 120 two-endpoint settings, both peer preparations and both simulated stations.")
