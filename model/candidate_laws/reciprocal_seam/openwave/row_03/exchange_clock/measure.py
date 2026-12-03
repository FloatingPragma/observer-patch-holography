"""Row 3. Test whether a native strict birth excites the exchange beat."""

import argparse
from collections import defaultdict
from itertools import permutations, product
import json
from math import asin, atan2, log, pi, sqrt
from pathlib import Path

import numpy as np
from scipy.linalg import eigh
from scipy.sparse import csr_matrix
from scipy.sparse.linalg import expm_multiply

from model.executable_model.carrier import CELL_SEAMS
from model.experiments.joined_seam.replay import KAPPA
from ..release_clock import ARCHIVES, birth_density, cuts, residence_weights


OUT = Path(__file__).with_name("results.json")
TIMES = np.array([0, pi/4, pi/2, 0.71*pi, pi, 1.5*pi, 2*pi, 3*pi, 4*pi])
SHOTS, SEED, ALPHA = 32768, 2026120317, .01
ORDER = tuple(product((-1,0,1),repeat=2))
PAULI = {
    "X": np.array([[0,1],[1,0]]),
    "Y": np.array([[0,-1j],[1j,0]]),
    "Z": np.diag([1,-1]),
}
READS = (("X","X"),("Y","X"),("Z","Z"))


def phase_stats(prob):
    support = np.array([a!=0 and b!=0 for a,b in ORDER], dtype=int)
    products = np.array([a*b for a,b in ORDER])
    first = np.array([a*(b!=0) for a,b in ORDER])
    return np.array([prob[0] @ support, prob[0] @ products, prob[1] @ products,
                     prob[2] @ first])


def generator(n, edges):
    """Build 2H on ordered up/down locations with no double occupancy."""
    words = list(permutations(range(n),2))
    lookup = {v:i for i,v in enumerate(words)}
    total = np.zeros((len(words),)*2,dtype=np.int64)
    reverse = [lookup[b,a] for a,b in words]
    for p,q in edges:
        local = np.zeros_like(total)
        for i,(a,b) in enumerate(words):
            site = lambda v: q if v==p else p if v==q else v
            j = lookup[site(a),site(b)]
            local[i,i] += 1 + 2*KAPPA*int((p in (a,b)) != (q in (a,b)))
            local[j,i] -= 1
        assert np.array_equal(local,local.T)
        assert np.array_equal(local,local[np.ix_(reverse,reverse)])
        total += local
    return words,reverse,total


def projector(axis, sign):
    effect = np.zeros((3,3),complex)
    if sign==0:
        effect[0,0]=1
    else:
        effect[1:,1:]=(np.eye(2)+sign*PAULI[axis])/2
    return effect


EFFECTS = np.array([[np.kron(projector(x,a),projector(y,b)) for a,b in ORDER] for x,y in READS])


def local_density(amp, words, ports):
    """Trace every other port. Local basis is vacancy, upper, lower."""
    blocks = defaultdict(lambda: np.zeros(9,complex))
    for (up,down),coeff in zip(words,amp,strict=True):
        occ = {up:1,down:2}
        left,right = (occ.pop(p,0) for p in ports)
        blocks[tuple(sorted(occ.items()))][3*left+right] += coeff
    matrix = sum(np.outer(v,v.conj()) for v in blocks.values())
    assert abs(np.trace(matrix)-1)<4e-13
    return matrix


def evolve(h, v, rates):
    spectrum,basis = eigh(h/2)
    use = basis.conj().T @ v
    state = basis @ (np.exp(-1j*np.outer(spectrum,rates))*use[:,None])
    for time,a in zip(rates,state.T,strict=True):
        alternative = expm_multiply(-.5j*time*csr_matrix(h),v)
        np.testing.assert_allclose(a,alternative,atol=1e-11,rtol=0)
    return state.T


def simulate(n, edges, ports, load_order, rng, half_width, strength):
    words,reverse,h = generator(n,edges)
    u,d = words.index(ports),words.index(ports[::-1])
    native = np.asarray(birth_density(load_order)).astype(float)
    ray = np.zeros(len(words))
    ray[[u,d]] = [1/sqrt(2),-1/sqrt(2)]
    np.testing.assert_allclose(np.outer(ray[[u,d]],ray[[u,d]]),native[1:3,1:3],rtol=0,atol=3e-15)
    assert np.array_equal(ray[reverse],-ray)
    # Either original partner Z outcome is retained. Conditional rays
    # have both exchange parities and the two beat signs are opposite.
    seeds = {"strict_birth":ray,"partner_lower":np.eye(len(words))[u],
             "partner_upper":np.eye(len(words))[d]}
    records = {}
    for label,v in seeds.items():
        states = evolve(h,v,strength*TIMES)
        if label=="strict_birth":
            np.testing.assert_allclose(states[:,reverse],-states,rtol=0,atol=2e-12)
        table = []
        for index,(time,amplitude) in enumerate(zip(TIMES,states,strict=True)):
            matrix = local_density(amplitude,words,ports)
            p = np.einsum("xyij,ji->xy",EFFECTS,matrix).real
            assert np.min(p)>-1e-13
            p = p.clip(0,1)
            p[p<1e-25]=0
            p /= p.sum(axis=1,keepdims=True)
            observed = np.array([rng.multinomial(SHOTS,pp) for pp in p])
            assert np.all(observed.sum(axis=1)==SHOTS)
            stats = phase_stats(p)
            np.testing.assert_allclose(phase_stats(observed/SHOTS),stats,atol=half_width,rtol=0)
            if label=="strict_birth":
                np.testing.assert_allclose(stats,[stats[0],-stats[0],0,0],rtol=0,atol=2e-12)
            if n==2 and label!="strict_birth":
                sign = 1 if label=="partner_lower" else -1
                np.testing.assert_allclose(stats,[1,0,sign*np.sin(strength*time),sign*np.cos(strength*time)],
                                           rtol=0,atol=2e-12)
            # Independent local contraction of the two-occupation sector.
            alpha,beta = amplitude[[u,d]]
            expected = [abs(alpha)**2+abs(beta)**2,2*(alpha.conjugate()*beta).real,
                        2*(alpha.conjugate()*beta).imag,abs(alpha)**2-abs(beta)**2]
            np.testing.assert_allclose(stats,expected,rtol=0,atol=2e-12)
            table.append({"delay_index":index,"exposure":round(float(time),12),
                          "simulated_sign_histograms": observed.tolist(),
                          "exact_stats_including_vacancy":stats.round(10).tolist()})
        records[label] = table
    # Ignoring the launch sign gives the equal mixture, cancelling signed
    # beat quadratures under both continuous apertures, at every delay.
    one = np.array([r["exact_stats_including_vacancy"] for r in records["partner_lower"]])
    two = np.array([r["exact_stats_including_vacancy"] for r in records["partner_upper"]])
    np.testing.assert_allclose(one[:,2:]+two[:,2:],0,rtol=0,atol=2e-10)
    return {"ports":n,"links":len(edges),"ordered_two_load_states":len(words),
            "exchange_strength":strength,"readout_ports":ports,"records":records}


def run():
    owners,birth,loads,later = cuts(2)
    assert owners==(166,167) and len(later)==4
    aperture_stats = residence_weights()
    rng = np.random.default_rng(SEED)
    total = 4*3*3*len(TIMES)
    width = sqrt(2*log(2*total/ALPHA)/SHOTS)
    edges = tuple(tuple(sorted(e)) for e in CELL_SEAMS)
    support = edges[0]
    assert support == (0,1)
    apertures = {
        "isolated":simulate(2,(support,),support,loads,rng,width,1.),
        "isolated_three_halves_strength":simulate(2,(support,),support,loads,rng,width,1.5),
        "whole_cell":simulate(12,edges,support,loads,rng,width,1.),
    }
    # The first nonzero delay has a known phase branch in both controls.
    # Infer a rate from observed YX and ZI rather than from the generator.
    rate_radius = asin(sqrt(2)*width)/TIMES[1]
    for name,strength in (("isolated",1.),("isolated_three_halves_strength",1.5)):
        panel = apertures[name]["records"]["partner_lower"][1]
        _,_,y,z = phase_stats(np.array(panel["simulated_sign_histograms"])/SHOTS)
        measured = atan2(y,z)/TIMES[1]
        assert abs(measured-strength) <= rate_radius
        apertures[name]["angular_rate_on_first_positive_branch"] = {
            "estimate":measured,"simultaneous_99pct_interval":[measured-rate_radius,measured+rate_radius]
        }
    return {
        "law":"Reciprocal Seam",
        "native_cut":{"level":2,"small_archive_sha256":ARCHIVES[2],"owners":owners,
                      "starting_loads":loads,"birth_service_rank":birth,
                      "ordinary_later_services":later,
                      "exact_uncorrected_HOME_XX_correlation_at_written_cut":[
                          str(-aperture_stats[peer_load][0]) for _,_,_,peer_load in later]},
        "scope":("The strict write and subsequent quiet cuts use the named native archive; "
                 "the continuous constant-strength exchange apertures and the launch sign meter are "
                 "declared instrumented comparisons. Exposure is in model generator units."),
        "strict_birth_singlet_probability":1,
        "launch_partner_Z_outcome_probabilities":{"lower":.5,"upper":.5},
        "readout_settings":READS,"joint_outcome_order_first_then_second":ORDER,
        "reported_statistics_order":["both_present","XX_both","YX_both","ZI_both"],
        "sign_samples_per_setting":SHOTS,"seed":SEED,
        "simultaneous_99pct_count_error_bound":width,
        "apertures":apertures,
    }


def main():
    p = argparse.ArgumentParser(description=__doc__)
    mode = p.add_mutually_exclusive_group(required=True)
    mode.add_argument("--verify",action="store_true")
    mode.add_argument("--write",action="store_true")
    args = p.parse_args()
    text = json.dumps(run(),indent=2,allow_nan=False)+"\n"
    if args.write:
        OUT.write_text(text)
    else:
        assert OUT.read_text()==text, "Stored exchange clock record differs"
    print("Row 3 exchange-clock replay checked")


if __name__=="__main__":
    main()
