"""Observe an internal-colour transition across the geometric 3 + 5 split."""
import argparse
import json
from pathlib import Path

import numpy as np
from scipy.linalg import expm

from model.candidate_laws.mamenas_visser import candidate as law
from model.experiments.mamenas_visser_defect_catalogue.particle_search import colour_and_nucleons as colour
from model.experiments.mamenas_visser_family_measurements.gauge_bosons import __main__ as transfer
from .__main__ import SEAM, SEEDS

FILE = Path(__file__).with_name("colour_witness.json")
SEED = 1804046


def run():
    rng = np.random.default_rng(SEED)
    stock = next(r for r in json.loads(SEAM.read_bytes())["results"] if r["source_squared_mismatch"] == .64)
    phi = stock["stock_booking"]["phi_estimate"]
    # The same actual registered service is applied to both sharp first-sector ports.
    rotation = law.seam_kraus((0, 1), np.sqrt(phi))[0][:3, :3]
    common = np.kron(rotation, rotation)
    modes = colour.pair_modes()
    g1 = modes["g1"].reshape(3, 3)
    unit = expm(-1j*np.pi*np.sqrt(2)*g1/4)
    adjoint = np.kron(unit, unit.conj())
    weights = colour.pair_weights()
    target = colour.density(modes["g2"])
    alpha = .01/(2*len(SEEDS))
    span = np.sum(np.ptp(weights["g2"], axis=1)**2)
    err = np.sqrt(span*np.log(2/alpha)/(2*transfer.TERMINAL_SHOTS))
    clock_labs = json.loads(FILE.with_name("results.json").read_bytes())["labs"]
    rows = []
    for seed, clock in zip(SEEDS, clock_labs, strict=True):
        if seed != clock["clock_seed"]:
            raise ValueError("Material clock provenance mismatch")
        appointment = next(i for i, bit in enumerate(clock["material_bits"], 1) if bit)
        readings = {}
        for name, transform in (("shared_native_only", np.eye(9)), ("internal_SU3_pulse", adjoint)):
            delivered = common @ transform @ modes["g3"]
            # Both product tomography frames follow the same measured native rotation.
            measured = colour.density(common.conj().T @ delivered)
            raw, estimate = transfer.trial_banks(measured, target, "g2", weights, rng)
            exact = float(np.vdot(modes["g2"], measured @ modes["g2"]).real)
            readings[name] = {"product_basis_counts": raw, "estimated_g2_fidelity": estimate,
                              "joint99_interval": [max(0., estimate-err), min(1., estimate+err)],
                              "finite_fidelity": round(exact, 12)}
        rows.append({"clock_seed": seed, "first_accepted_opportunity": appointment, "readings": readings})
    return {"schema":"oph.mv.gauge_family.colour_three_five.v1", "seed":SEED, "booked_phi":phi,
            "shots_per_local_basis_pair":transfer.TERMINAL_SHOTS,
            "real_symmetric_traceless":["g1","g3","g4","g6","g8"],
            "imaginary_antisymmetric":["g2","g5","g7"], "labs":rows}


if __name__ == "__main__":
    p=argparse.ArgumentParser(description=__doc__)
    grp=p.add_mutually_exclusive_group(required=True)
    grp.add_argument("--write",action="store_true")
    grp.add_argument("--check",action="store_true")
    args=p.parse_args()
    s=json.dumps(run(),indent=2,allow_nan=False)+"\n"
    if args.check:
        if FILE.read_text()!=s:
            raise SystemExit("Two-triplet colour witness differs")
        print("Geometric versus colour-action receipt reproduced.")
    else:
        FILE.write_text(s)

