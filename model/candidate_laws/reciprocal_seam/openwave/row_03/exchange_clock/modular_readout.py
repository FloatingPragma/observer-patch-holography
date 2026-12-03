"""Check a two-time weak read on the released observer and faithful controls."""

import argparse
import json
from math import log, sqrt
from pathlib import Path

import numpy as np
import sympy as sp

from ..release_clock import PAULI, birth_density, cuts


OUT = Path(__file__).with_name("modular-readout.json")
SEED = 2026120318
SHOTS = 16384
DELAYS = (0., .5, 1., 2., 3., 4.)


def weak_references():
    owners,rank,loads,_ = cuts(2)
    source = birth_density(loads)
    local = [
        sp.Matrix(2,2,lambda i,j:sum(source[2*i+k,2*j+k] for k in range(2))),
        sp.Matrix(2,2,lambda i,j:sum(source[2*k+i,2*k+j] for k in range(2))),
    ]
    assert local == [sp.eye(2)/2]*2
    # The three local sign menus recover every Pauli coefficient.
    signs = {key:[str(sp.trace(ref*(sp.eye(2)+a)/2)) for a in PAULI]
             for key,ref in zip(owners,local,strict=True)}
    assert all(row==["1/2"]*3 for row in signs.values())
    assert source*source==source and sp.trace(source)==1
    eigenvalues = [[str(ref[i,i]) for i in range(2)] for ref in local]
    return {"owners":owners,"strict_service_rank":rank,
            "native_single_time_plus_probabilities_in_X_Y_Z":signs,
            "faithful_weak_reference_spectra":eigenvalues,
            "joint_singlet_rank":1}


def test_reference(weights, rng, count_bound):
    x,y,_ = (np.array(a,dtype=complex) for a in PAULI)
    operators = (x,y)
    identity = np.eye(2)
    rho = np.diag(weights)
    effects = [[(identity+s*a)/2 for s in (-1,1)] for a in operators]
    rho_log = np.log(weights)
    angular_rate = float(rho_log[0]-rho_log[1])
    rows = []
    for u in DELAYS:
        # Heisenberg modular action rho^(iu) A rho^(-iu).
        evolve = np.diag(np.exp(-1j*u*rho_log))
        comparisons = []
        for index,b in enumerate(effects):
            probs = []
            for left in effects[0]:
                branch = evolve @ left @ rho @ left @ evolve.conj().T
                probs.extend(float(np.trace(a@branch).real) for a in b)
            p = np.clip(probs,0,1)
            p[p<1e-25] = 0
            p /= p.sum()
            counts = rng.multinomial(SHOTS,p)
            signs = np.array([1,-1,-1,1])
            exact = (np.cos if index==0 else np.sin)(angular_rate*u)
            assert np.isclose(p@signs,exact,atol=2e-14,rtol=0)
            assert abs(counts@signs/SHOTS-exact)<count_bound
            comparisons.append({"paired_sign_counts_mm_mp_pm_pp":counts.tolist(),
                                "exact_product_mean":round(float(exact),12)})
        rows.append({"modular_parameter":u,"XX_then_XY":comparisons})
    return {"reference_weights":weights,"phase_rate_per_modular_unit":angular_rate,
            "repeated_reads":rows}


def run():
    n = 3*2*len(DELAYS)
    bound = sqrt(2*log(2*n/.01)/SHOTS)
    rng = np.random.default_rng(SEED)
    results = {name:test_reference(w,rng,bound) for name,w in (
        ("native_weak_reference",(.5,.5)),
        ("prepared_bias_control_2_to_1",(2/3,1/3)),
        ("prepared_bias_control_3_to_1",(.75,.25)),
    )}
    assert results["native_weak_reference"]["phase_rate_per_modular_unit"]==0
    assert all(row["XX_then_XY"][0]["paired_sign_counts_mm_mp_pm_pp"][1:3]==[0,0]
               for row in results["native_weak_reference"]["repeated_reads"])
    return {"scope":("The reference probabilities use the archived strict write. "
                     "Repeated reads are exact finite modular-model predictions and seeded counts, "
                     "with a proposed sequential instrument and supplied biased controls. "
                     "These delays are not archived durations."),
            "native_birth_reference":weak_references(),"seed":SEED,"shots":SHOTS,
            "simultaneous_99pct_signed_mean_count_bound":bound,"comparisons":results}


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    mode=p.add_mutually_exclusive_group(required=True)
    mode.add_argument("--write",action="store_true")
    mode.add_argument("--verify",action="store_true")
    args=p.parse_args()
    text=json.dumps(run(),indent=2,allow_nan=False)+"\n"
    if args.write:
        OUT.write_text(text)
    else:
        assert OUT.read_text()==text,"Stored modular-readout records differ"
    print("Row 3 weak modular-readout records checked")
