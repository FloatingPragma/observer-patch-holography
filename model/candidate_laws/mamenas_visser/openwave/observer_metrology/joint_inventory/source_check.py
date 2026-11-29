"""Six-level joint probes and a direct local check of the generator identities."""
import argparse
import hashlib
import json
import math
from itertools import product
from pathlib import Path

import numpy as np
from scipy.linalg import expm
from model.candidate_laws.mamenas_visser import candidate as law
from model.executable_model import carrier

HERE=Path(__file__).resolve().parent
I=np.eye(3)


def spin_block(edge,sector):
    op=law.seam_kraus(tuple(sorted(edge)),math.sqrt(2))[sector]
    sl=slice(3*sector,3*sector+3)
    block=op[sl,sl]
    if np.linalg.norm(block.imag)>1e-12 or np.linalg.norm(block.T@block-I)>1e-12 or np.linalg.det(block).real<=0:
        raise ArithmeticError("registered sector turn is not a proper rotation")
    return block.real


def generator(r):
    angle=math.acos((r.trace()-1)/2)
    if angle>=math.pi/2:
        raise ArithmeticError("the pair rotation logarithm can wrap")
    return angle*(r-r.T)/(2*math.sin(angle))


def comm(a,b):
    return a@b-b@a


def local_generators(inputs):
    ordinary = [[spin_block(e,s) for s in (0,1)] for e in inputs["edge_order"]]
    rotations = [[generator(r) for r in sectors] for sectors in ordinary]
    residual=0
    min_rank_margin=1
    for edge, gens in zip(ordinary,rotations):
        for a,b in product((0,1),repeat=2):
            residual=max(residual,np.max(abs(expm(np.kron(gens[a],I)+np.kron(I,gens[b]))
                                           -np.kron(edge[a],edge[b]))))
    for i in range(len(rotations)):
        left,right=rotations[i-1],rotations[i]
        for a,b,c in product((0,1),repeat=3):
            le=np.kron(np.kron(left[a],I)+np.kron(I,left[b]),I)
            ri=np.kron(I,np.kron(right[b],I)+np.kron(I,right[c]))
            delta=comm(left[b],right[b])
            again=comm(left[b],delta)
            residual=max(residual,np.max(abs(comm(le,ri)-np.kron(I,np.kron(delta,I)))),
                         np.max(abs(comm(le,comm(le,ri))-np.kron(I,np.kron(again,I)))))
            system=np.vstack([np.kron(I,m)-np.kron(m.T,I) for m in (delta,again)])
            singular=np.linalg.svd(system,compute_uv=False)
            if singular[-1]>1e-12:
                raise ArithmeticError("the scalar local meter should commute")
            min_rank_margin=min(min_rank_margin,singular[-2])
    if residual>1e-12 or min_rank_margin<1e-5:
        raise ArithmeticError("failed site-localization or commutant check")
    for cells,external in inputs["external_seams"].items():
        n=int(cells)
        board=carrier.cell() if n==1 else carrier.federation({20:0,80:1,320:2}[n])
        if list(map(list,board.external))!=external:
            raise ValueError("gateway source mismatch")
        for k in range(n):
            for a,b in inputs["edge_order"]:
                if 12*k+a not in board.neighbours[12*k+b]:
                    raise ValueError("offered cell-cycle contact absent from carrier")
    return {"local_triples_checked":12*8,"min_nonzero_local_singular":round(float(min_rank_margin),10),
            "generator_check_within":1e-12}


def born(operators,ray,read):
    return sum(float(abs(np.vdot(read,k@ray))**2) for k in operators)


def joint_experiments(inputs):
    edge=tuple(inputs["edge_order"][0])
    ops=law.seam_kraus(edge,math.sqrt(2))
    joint=law.pair_kraus(ops)
    rows={}
    for s in (0,1):
        indices=np.arange(3*s,3*s+3)
        trace=np.zeros((6,6))
        trace[indices,indices]=1/math.sqrt(3)
        tr=trace.ravel()
        other=np.zeros((6,6))
        other[indices,np.roll(indices,1)]=1/math.sqrt(3)
        wave=(tr+other.ravel())/math.sqrt(2)
        u=sum(ops)
        decoder=np.kron(u.conj().T,u.conj().T)
        phase=np.eye(36)+(1j-1)*np.outer(tr,tr)
        rows[str(s)]={
            "trace_both_ends":born(joint,tr,tr),
            "trace_one_end":born([np.kron(k,np.eye(6)) for k in ops],tr,tr),
            "joint_echo":born([decoder@k for k in joint],wave,wave),
            "joint_echo_changed_relative_phase":born([decoder@phase@k for k in joint],wave,wave)}
    shots=2**18
    banks={}
    for seed in (174391,312197):
        rng=np.random.default_rng(seed)
        lab={}
        for s,values in rows.items():
            lab[s]={}
            for name,p in values.items():
                yes=int(rng.binomial(shots,float(np.clip(p,0,1))))
                lab[s][name]=[yes,shots-yes]
        banks[str(seed)]=lab
    return {"law_sha256":hashlib.sha256(Path(law.__file__).read_bytes()).hexdigest(),
            "physical_edge":list(edge),"exact_from_native_matrices":{s:{k:round(p,12) for k,p in w.items()} for s,w in rows.items()},
            "joint_projector_readout":"yes,complement","shots_per_bank":shots,"simulated_banks":banks,
            "simultaneous_99pct_half_width":round(math.sqrt(math.log(2*16/.01)/(2*shots)),10),
            "generator_checks":local_generators(inputs)}


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--emit",action="store_true")
    args=p.parse_args()
    data=joint_experiments(json.loads((HERE/"INPUT.json").read_text()))
    actual=json.dumps(data,indent=2)+"\n"
    if args.emit:
        print(actual,end="")
    elif actual!=(HERE/"JOINT_READS.json").read_text():
        raise SystemExit("native joint-read receipt differs")
    else:
        print("The pinned joint services, connected menus and measured controls reproduce.")
