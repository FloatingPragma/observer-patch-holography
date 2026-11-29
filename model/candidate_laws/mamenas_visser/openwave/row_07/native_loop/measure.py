"""Acquire the three-copy cycle on native edge heralds and the matched physical rotation records."""
import argparse
import gzip
import json
from itertools import product
from pathlib import Path

import numpy as np

from model.candidate_laws.mamenas_visser.openwave.row_03.weighed_return.instrument import source
from model.candidate_laws.mamenas_visser.openwave.row_07.whole_exchange import exchange
from model.candidate_laws.mamenas_visser.openwave.row_07.whole_exchange.__main__ import SOURCES, load_sources, rest
from model.experiments.mamenas_visser_family_measurements.electron_prediction.identity import __main__ as identity


HERE = Path(__file__).resolve().parent
SIGNS = tuple(product((1,-1), repeat=3))
SEEDS = (771137, 771151)
LOOP_STARTS = 2**32
TURN_STARTS = 2**21
EDGES = ((0,1),(1,2),(2,0))
CASES = ("triangle","reverse","fold","quarter_plate","half_plate","locations")
CYCLE = np.exp(2j*np.pi*np.arange(3)/3)


def entrance():
    excerpt, contrast, _ = load_sources()
    _, raw, modes, _, _ = source(excerpt,4,contrast)
    sector = rest.sphere.first_word(excerpt)[4]
    weights = np.abs(modes.conj().T @ raw)**2
    sites = exchange.face(4)
    q = [float(weights[1]),float(weights[0]),float(weights[0])]
    return sites, sector, modes, q


def trimer(sites, sector, modes, edge, sign):
    """Full 27-entry trimer in the measured single-stock frame, conditional on its sign."""
    first = tuple(int(k==edge[0]) for k in range(3))
    start = exchange.ket(first)
    branch = (start+sign*exchange.permutation(edge)@start)/2
    assert abs(np.vdot(branch,branch)-.5)<1e-12
    turn = exchange.local_pulse(sites,edge,modes,sector, np.sqrt(2.) if sign<0 else 0.)
    return np.sqrt(2.)*(turn@branch)


def enrollment(rng, shots, q, copies):
    probs = np.asarray([np.prod([p if b else 1-p for p,b in zip(q*copies,bits,strict=True)])
                        for bits in product((0,1),repeat=3*copies)])
    return rng.multinomial(shots,probs/probs.sum()).tolist()


def cycle_prob(z):
    p = (1+2*np.real(z*CYCLE.conj()))/3
    assert min(p)>-1e-12 and abs(sum(p)-1)<1e-12
    return np.maximum(0,p)/sum(np.maximum(0,p))


def face_banks(rng, q, states, arm):
    enrolled = enrollment(rng, LOOP_STARTS, q, 3)
    signs = rng.multinomial(enrolled[-1], [1/8]*8)
    if arm=="reverse":
        edges = ((0,2),(2,1),(1,0))
    elif arm=="fold":
        edges = (EDGES[0],EDGES[1],EDGES[0])
    else:
        edges = EDGES
    records=[]
    for signature, active in zip(SIGNS,signs,strict=True):
        rays=[states[(edge,s)].copy() for edge,s in zip(edges,signature,strict=True)]
        if arm in ("quarter_plate","half_plate"):
            value = 1j if arm=="quarter_plate" else -1
            rays[2][[w[0]==1 for w in exchange.WORDS]] *= value
        if arm=="locations":
            # Every recorded position projects a copy onto its identified location ray.
            loc_words = list(product(*edges))
            origins = rng.multinomial(active, [1/8]*8)
            rows = [rng.multinomial(k,cycle_prob(float(i==j==h))).tolist()
                    for (i,j,h),k in zip(loc_words,origins,strict=True)]
        else:
            z = np.prod([np.vdot(v,rays[(i+1)%3]) for i,v in enumerate(rays)])
            rows = [rng.multinomial(active,cycle_prob(z)).tolist()]
        records.append(rows)
    return {"enrollment":enrolled, "sign_then_location_then_cyclic":records}


def rotation_banks(rng, q, states, local, word, reading):
    enrolled = enrollment(rng,TURN_STARTS,q,1)
    sign_counts = rng.multinomial(enrolled[-1],[.5,.5])
    operator = np.kron(local,np.kron(local,local))
    quadrature = []
    for s,n in zip((1,-1),sign_counts,strict=True):
        wave = states[(EDGES[0],s)]
        z = 0j if word=="which_path" else np.vdot(wave,operator@wave)
        prob = float(np.clip((1+(z.real if reading=="real" else z.imag))/2,0.,1.))
        yes = int(rng.binomial(n,prob))
        quadrature.append([yes,int(n)-yes])
    return {"enrollment":enrolled,"sign_then_fringe":quadrature}


def run():
    sites, sector, modes, q = entrance()
    states = {(e,s):trimer(sites,sector,modes,e,s) for e in (*EDGES,(0,2),(2,1),(1,0)) for s in (1,-1)}
    history = identity.spatial_controls(4,sector,identity.actions(),modes[:,[1,0,2]])
    # For every whole-face reading the physical group word must close ALL addresses.
    group = identity.actions()
    physical_axes = identity.law.port_vectors()[0]
    five = next(g for g in group if g[0][4]==4 and
                abs(np.trace(g[1])-(1+np.sqrt(5))/2)<1e-12 and
                identity.Rotation.from_matrix(g[1]).as_rotvec()@physical_axes[4]>0)
    x, y = [next(g for g in group if np.allclose(g[1],a,atol=1e-12,rtol=0))
            for a in (np.diag([1,-1,-1]),np.diag([-1,1,-1]))]
    address_paths={}
    for label,perms in {"turn_2pi":[five[0]]*5,"turn_4pi":[five[0]]*10,
                        "perpendicular_commutator":[x[0],y[0],np.argsort(x[0]),np.argsort(y[0])]}.items():
        trajectory=[list(sites)]
        for perm in perms:
            trajectory.append([int(perm[j]) for j in trajectory[-1]])
        assert trajectory[-1]==list(sites)
        address_paths[label]=trajectory
    output={}
    for seed in SEEDS:
        rng = np.random.default_rng(seed)
        cycles={arm:face_banks(rng,q,states,arm) for arm in CASES}
        turns={}
        for label, arms in history.items():
            turns[label]={}
            for name in ("canonical_vector","scalar_phase","geometric_spinor","which_path"):
                op=arms["canonical_vector"] if name=="which_path" else arms[name]
                local=modes.conj().T@op@modes
                turns[label][name]={key:rotation_banks(rng,q,states,local,name,key) for key in ("real","imag")}
        output[str(seed)]={"cycle":cycles,"rotation":turns}
    meta={"schema":"oph.mv.ow07.native_loop.v1","cycle_shots":LOOP_STARTS,"turn_shots":TURN_STARTS,
          "face":sites,"sector":sector,"seeds":SEEDS,"admission_probabilities":q,
          "rotation_address_paths":address_paths,"signed_comparisons_upper_bound":4096,"family_error":.01,
          "source_sha256":{k:v[1] for k,v in SOURCES.items()},
          "counts_layout":"Each 9- or 3-bit enrollment pattern is ordered lexicographically, 0 refused, 1 admitted. All-ones opens the contact comparison. Cycles have three signs with + before -, then one bin or 8 lexicographic endpoint choices, then [1, omega, conjugate(omega)] multiplicities. Rotation has one sign (+ then -) and a pair of binary reference counts per quadrature."}
    return meta,output


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    args=parser.add_mutually_exclusive_group()
    args.add_argument("--write",action="store_true")
    args.add_argument("--check",action="store_true")
    save=parser.parse_args().write
    meta,counts=run()
    data=(json.dumps(meta,indent=2,sort_keys=True,allow_nan=False)+"\n").encode()
    banks=(json.dumps(counts,sort_keys=True,separators=(",",":"))+"\n").encode()
    if save:
        (HERE/"results.json").write_bytes(data)
        (HERE/"counts.json.gz").write_bytes(gzip.compress(banks,mtime=0))
    elif data!=(HERE/"results.json").read_bytes() or banks!=gzip.decompress((HERE/"counts.json.gz").read_bytes()):
        raise SystemExit("Native triangle or rotation records differ")
    print("Reproduced both observers' original donor refusals, eight sign words, retained paths and full-turn readings.")


if __name__=="__main__":
    main()
