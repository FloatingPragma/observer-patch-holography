"""Prepare the physical cross-sector link at its two destination ports from two donors."""
import argparse
import hashlib
import itertools
import json
import math
from pathlib import Path

import numpy as np

from . import apparatus as a
from . import detectors,timing

ORIGINAL=2**26
HERE=Path(__file__).resolve().parent
KEYS=[(sgn,k) for sgn in (1,-1) for k in range(3)]


def chart_library():
    charts=[]
    for perm in itertools.permutations(range(3)):
        for s in itertools.product((-1,1),repeat=3):
            m=a.I[:,perm]@np.diag(s)
            if np.linalg.det(m)>.5:charts.append(m)
    return charts


def prepared_donors():
    board=a.carrier.federation(0)
    assert {(18,19,20),(12,13,17)}<=set(board.faces())
    assert {(12,19),(13,20)}<=set(board.seams)
    charts=chart_library();readings=[]
    for axis in (1,2):
        signs=[]
        target=np.diag([int(k in (0,axis))/math.sqrt(2) for k in range(3)])
        for j in range(3):
            incoming=a.D[:,:,j]*math.sqrt(3)
            i,k=next((i,k) for i,u in enumerate(charts) for k,v in enumerate(charts)
                     if np.linalg.norm(u@incoming@v.T-target)<1e-13)
            signs.append([i,k])
        readings.append(signs)
    return readings


def native_compression(side):
    # Guard the polarized one-sector reduction against native endpoint measurement.
    T=np.eye(36).reshape(6,6,36).swapaxes(0,1).reshape(36,36)
    e=np.eye(6)[:,3*side:3*side+3];embed=np.kron(e,e)
    edge=(7,0) if side==0 else (8,1)
    ops=a.law.pair_kraus(a.law.seam_kraus(edge,0.))
    reduced=[]
    for sign,j in KEYS:
        pre=(np.eye(36)+sign*T)@embed/2
        projected=[np.kron(e.T,e[:,j][None,:])@k@pre for k in ops]
        t=sum(projected)
        assert sum(np.linalg.norm(op)>1e-13 for op in projected)==1
        np.testing.assert_allclose(t,np.kron(a.I,a.I[j:j+1])@(np.eye(9)+sign*a.SWAP)/2,atol=1e-13)
        reduced.append(t)
    np.testing.assert_allclose(sum(k.T@k for k in reduced),np.eye(9),atol=1e-14)
    return reduced


def make(station,dephased,park=False):
    condition="dephased link" if dephased else "coherent link"
    rng=a.random(station,condition,"resource preparation")
    words=[3*i+j for i in (0,1) for j in (0,2)]
    tagged=rng.multinomial(ORIGINAL,[1/9]*9).reshape(3,3)
    initial=np.zeros((9,9));initial[words,words]=.5
    components=[initial]
    if dephased:components=[np.diag(np.eye(9)[i])*.5 for i in words]
    kernels=[native_compression(s) for s in (0,1)]
    stages=[];remaining=ORIGINAL
    for side,anchor in ((0,None),(1,None),(0,1),(0,2),(1,1),(1,2)):
        mats=kernels[side]
        grant=0 if anchor is None else anchor
        if anchor is not None:
            mats=[k@np.kron(a.I,a.I[anchor][:,None]) for k in mats]
        if park and anchor==2:
            # Ordinary zero-posting service, followed by the same anchor reader.
            mats=[a.I*(i==grant) for i in range(6)]
        branches=[[op@v if side==0 else v@op.T for v in components] for op in mats]
        probabilities=[sum(float(np.vdot(v,v).real) for v in branch) for branch in branches]
        assert abs(sum(probabilities)-1)<2e-13
        failed=int(rng.negative_binomial(remaining,1/9))
        ss=timing.complete_draw(rng,failed,[4,2,2]).tolist()+[remaining]
        counts=timing.complete_draw(rng,remaining,probabilities).tolist()
        stages.append({"side":side,"fresh_anchor":anchor,"remaining_originals":remaining,
                       "precheck_signs":ss,"native_sign_and_return_colour":counts,
                       "kept_bin":grant,"computed_grant":a.rd(probabilities[grant])})
        remaining=counts[grant]
        components=[v/math.sqrt(probabilities[grant]) for v in branches[grant]]
    rho=sum(np.outer(v.ravel(),v.ravel().conj()) for v in components)
    omega=a.I.ravel()/math.sqrt(3)
    wanted=np.diag(omega**2) if dephased else np.outer(omega,omega)
    if np.linalg.norm(rho-wanted)>2e-13:raise ValueError("commissioned resource fails its trace-pair comparison")
    native=a.material(station,condition)
    ready=timing.ready_cohort(station,condition,native,"uncopied source-to-daughter",remaining)
    terminal=detectors.material_read(station,condition,ready,native,"two-donor source final bank")
    return {"original_pairs":ORIGINAL,"donor_colour_bins_3x3":tagged.tolist(),"stages":stages,
            "resource_successes":remaining,"rejected_before_six_face_enrollment":ORIGINAL-remaining,
            "trace_pair_fidelity":a.rd(np.vdot(omega,rho@omega).real),"nuclear_originals":remaining,
            "reaction_clock":ready,"joint_observations":terminal}


def main():
    parser=argparse.ArgumentParser();g=parser.add_mutually_exclusive_group()
    g.add_argument("--write",action="store_true");g.add_argument("--mutate",action="store_true");g.add_argument("--check",action="store_true")
    args=parser.parse_args()
    try:
        result={"schema":"oph.mv.mixed_sector_resource.v1","donor_geometry":[[19,20,18],[12,13,17]],
                "proper_charts_by_source_and_measured_colour":prepared_donors(),
                "complete_stage_labels":[list(k) for k in KEYS],"stations":{s:{("dephased" if d else "coherent"):make(s,d,args.mutate)
                for d in (False,True)} for s in a.STATIONS}}
    except ValueError as err:raise SystemExit(str(err))
    for lab in result["stations"].values():
        for name,row in lab.items():
            assert abs(row["resource_successes"]/ORIGINAL-3/1024)<.00008
            assert abs(row["joint_observations"]["original_first_hits"]/ORIGINAL-(1-2**-8)/3072)<.00003
            if name=="coherent":assert row["joint_observations"]["nuclear_witness"]["lower_determinant_fidelity_99"]>.98
    data=(json.dumps(result,sort_keys=True,separators=(',',':'))+'\n').encode()
    path=HERE/"RESOURCE.json"
    if args.write:path.write_bytes(data)
    elif data!=path.read_bytes():raise SystemExit("two-donor resource receipt differs")
    print("two-catalogue-face source receipt",hashlib.sha256(data).hexdigest())


if __name__=="__main__":main()
