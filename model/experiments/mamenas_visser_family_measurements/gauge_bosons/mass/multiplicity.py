"""Test independent endpoint response weights for the exploratory W/Z assignment."""
import argparse
import json
from pathlib import Path

import numpy as np
from scipy.stats import beta

from model.candidate_laws.mamenas_visser import candidate as law
from model.experiments.mamenas_visser.clock_bridge import projector
from .__main__ import PDG, SEAM, SEEDS, ratio

HERE = Path(__file__).resolve().parent
FILE = HERE / "endpoint_weights.json"
SHOTS = 2**34
SEED = 2441073
STOCKS = (.64, 1.44)
ARMS = ("one_endpoint", "independent_pair", "coherent_pair")
COUNT = len(SEEDS)*len(STOCKS)*2*len(ARMS)


def probabilities(phi, sector):
    s = np.sqrt(phi)
    gamma, delta = law.cell_seam_terms((0, 1))
    block = slice(3*sector, 3*sector+3)
    _, frame = np.linalg.eigh((1j*s*gamma+s*s*delta)[block, block])
    zero, high = [np.pad(v, (3*sector, 3*(1-sector))) for v in frame[:, 1:].T]
    hand = (zero+high)/np.sqrt(2)
    operators = law.pair_kraus(law.seam_kraus((0, 1), s))
    # Identical two-endpoint service and material booking for all three arms.
    def ret(vector):
        rho = projector(vector)
        return float(np.trace(law.channel(operators, rho) @ rho).real)
    return [ret(np.kron(hand, zero)), ret(np.kron(hand, hand)),
            ret((np.kron(zero, zero)+np.kron(high, high))/np.sqrt(2))]


def return_record(rng, p, arm):
    yes = int(rng.binomial(SHOTS, round(p, 14)))
    a = .01/(2*COUNT)
    interval = [beta.ppf(a, yes, SHOTS-yes+1), beta.ppf(1-a, yes+1, SHOTS-yes)]
    # This effective gap equals twice the std. dev. of the dimensionless sum generator
    # in the specified source. The independent-pair inversion uses two identical hands.
    def gap(f):
        if arm == "independent_pair":
            return float(2*np.sqrt(2)*np.arccos(f**.25))
        return float(2*np.arccos(np.sqrt(f)))
    return {"return_yes": yes, "return_joint99": list(map(float, interval)),
            "twice_rms_energy_spread": [gap(yes/SHOTS), gap(interval[1]), gap(interval[0])]}


def compare(strong, weak):
    a, lo_a, hi_a = strong["twice_rms_energy_spread"]
    b, lo_b, hi_b = weak["twice_rms_energy_spread"]
    readings = [float(ratio(a, b)), float(ratio(lo_a, hi_b)), float(ratio(hi_a, lo_b))]
    return {"W_over_Z": readings, "W_GeV_central_Z": [PDG["Z_GeV"]*v for v in readings]}


def run():
    scan = json.loads(SEAM.read_bytes())["results"]
    clock = json.loads((HERE/"results.json").read_bytes())["labs"]
    rng = np.random.default_rng(SEED)
    results = []
    for nominal in STOCKS:
        phi = next(s["stock_booking"]["phi_estimate"] for s in scan if s["source_squared_mismatch"] == nominal)
        p = [probabilities(phi, sector) for sector in range(2)]
        for lab in clock:
            records = [{arm: return_record(rng, chance, arm) for arm, chance in zip(ARMS, ps, strict=True)}
                       for ps in p]
            a, b = records
            hypotheses = {s+"__"+t: compare(a[s], b[t]) for s,t in (
                ("one_endpoint", "one_endpoint"), ("one_endpoint", "independent_pair"),
                ("independent_pair", "independent_pair"), ("one_endpoint", "coherent_pair"))}
            opp = next(i for i,v in enumerate(lab["material_bits"],1) if v)
            results.append({"nominal_phi": nominal, "booked_phi": phi, "clock_seed": lab["clock_seed"],
                            "first_accepted_opportunity": opp, "records_by_sector": records,
                            "assignments_strong__weak": hypotheses})
    bare_ratio = ((1+np.sqrt(5))/2)**-2
    geometric = {k: float(PDG["Z_GeV"]*ratio(1, bare_ratio*w))
                 for k,w in {"single_single":1, "single_independent":np.sqrt(2),
                             "pair_pair":1, "single_coherent":2}.items()}
    return {"schema":"oph.mv.gauge_family.endpoint_strengths.v1", "seed":SEED,
            "shots_per_bank":SHOTS, "bank_count":COUNT, "joint_confidence":.99,
            "design":"exploratory after inspecting the single-endpoint W residual",
            "PDG":PDG, "geometric_Z_anchored_W_GeV":geometric, "rows":results}


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    grp = p.add_mutually_exclusive_group(required=True)
    grp.add_argument("--write", action="store_true")
    grp.add_argument("--check", action="store_true")
    args = p.parse_args()
    data = json.dumps(run(), indent=2, allow_nan=False)+"\n"
    if args.check:
        if FILE.read_text() != data:
            raise SystemExit("Endpoint multiplicity receipt differs")
        print("Two-endpoint strength receipt reproduced.")
    else:
        FILE.write_text(data)

