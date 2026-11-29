"""Capacity standards and the measured residuals in a shared two-contact receiver."""
import argparse
import gzip
import hashlib
import json
import math
from functools import cache
from itertools import product

import numpy as np

from . import __main__ as receiver
from ...row_03.weighed_return.instrument import loaded_source, mass, rest, source
from ...row_04.independent_release.flight import is_active

N = 2**20
SEEDS = (725211,725212)
LABELS = tuple(a+b for a,b in product("012", repeat=2)) + ("0L","L0","LL")
LEVELS = np.arange(3)


@cache
def instrument(edge, sector, position, code, arm):
    rotation = receiver.turn(edge, sector, is_active(code) and arm=="native")
    pair = np.kron(rotation, rotation) @ receiver.PROJECTIONS[code&1]
    return np.kron(pair,np.eye(3)) if position==0 else np.kron(np.eye(3),pair)


def prior_signs(d,c,code):
    bits = (code>>2, (code>>1)&1)
    return np.prod([(1+(2*v-1)*np.trace(rho@rho).real)/2 for rho,v in zip((d,c),bits,strict=True)])


def response(donors, frame, path, sector, arm):
    cold = receiver.outer(frame[:,0])
    start = np.kron(np.kron(donors[0],cold),donors[1])
    read = np.kron(np.kron(frame,frame),frame)
    table = np.zeros((8,8,3,3,3))
    for first in range(8):
        k = instrument(path[:2],sector,0,first,arm)
        branch = prior_signs(donors[0],cold,first) * k @ start @ k.conj().T
        w = np.trace(branch).real
        if w <= 1e-14:
            continue
        # Only the receiver has changed before the second contact. The other fresh donor remains independent.
        c = np.einsum("abcadc->bd",branch.reshape((3,)*6))/w
        for last in range(8):
            h = instrument((path[2],path[1]),sector,1,last,arm)
            post = prior_signs(donors[1],c,last) * h @ branch @ h.conj().T
            table[first,last] = np.diag(read.conj().T@post@read).real.reshape(3,3,3)
    if np.min(table)<-1e-12 or abs(table.sum()-1)>1e-11:
        raise ArithmeticError("three-register census")
    clean = np.maximum(table.round(13),0)
    return clean/clean.sum()


def run():
    ex,opt,*_ = loaded_source()
    tables, info = {}, {}
    for port in mass.PORTS:
        _,v,f,_,_=source(ex,port,opt["contrast"])
        frame=f[:,[2,0,1]]
        stocks={str(j):receiver.outer(frame[:,j]) for j in range(3)}
        stocks["L"]=receiver.outer(v)
        inputs={key:float(np.diag(frame.conj().T@rho@frame).real@LEVELS) for key,rho in stocks.items()}
        path=receiver.path_for(port)
        sector=rest.sphere.first_word(ex)[port]
        tables[str(port)]={}
        info[str(port)]=inputs
        for direction,route in (("forward",path),("reverse",path[::-1])):
            for arm in ("native","parked_turn"):
                group={}
                for labels in LABELS:
                    order=labels if direction=="forward" else labels[::-1]
                    group[labels]=response([stocks[k] for k in order],frame,route,sector,arm)
                tables[str(port)][direction+"/"+arm]=group
    raw, summaries=[],[]
    t=np.indices((3,3,3))
    total=t.sum(axis=0)
    for seed in SEEDS:
        rng=np.random.default_rng(seed)
        banks, lab={},{}
        for p,order in tables.items():
            banks[p],lab[p]={},{}
            for move,group in order.items():
                banks[p][move],lab[p][move]={},{}
                for load,law in group.items():
                    obs=rng.multinomial(N,law.ravel()).reshape(law.shape)
                    triple=obs.sum(axis=(0,1))
                    prediction=law.sum(axis=(0,1))
                    initial=sum(info[p][k] for k in load)
                    lab[p][move][load]={
                        "receiver":round(float((triple*t[1]).sum()/N),10),
                        "predicted_receiver":round(float((prediction*t[1]).sum()),10),
                        "input_expected_total":round(initial,10),
                        "total_minus_input":round(float((triple*total).sum()/N-initial),10),
                        "predicted_total_minus_input":round(float((prediction*total).sum()-initial),10),
                    }
                    # Compact lossless sparse encoding. List every nonzero sign/level tuple count.
                    flat=obs.ravel()
                    banks[p][move][load]=[[int(i),int(flat[i])] for i in np.flatnonzero(flat)]
        summaries.append(lab); raw.append(banks)
    encoded=receiver.encode({"shape":[8,8,3,3,3],"axes":["first public code","second public code",
              "first-visited donor","common receiver","second-visited donor"],"labs":raw,"seeds":SEEDS})
    count_means=2*len(mass.PORTS)*2*2*len(LABELS)*2
    single=math.sqrt(math.log(2*count_means/.01)/(2*N))
    return {"schema":"mv.common.receiver.capacity.v1","shots":N,"seeds":SEEDS,"loads":LABELS,
            "source_inputs_rungs":info,"receiver_radius":2*single,"total_radius":6*single,
            "compressed_layout":"sparse original counts, nonnegative flat indices",
            "counts_sha256_uncompressed":hashlib.sha256(encoded).hexdigest(),"labs":summaries},encoded


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write",action="store_true")
    args=parser.parse_args()
    receipt,raw=run(); body=json.dumps(receipt,indent=1,allow_nan=False)+"\n"
    target=receiver.HERE/"capacity.json"; banks=receiver.HERE/"capacity-counts.json.gz"
    if args.write:
        target.write_text(body); banks.write_bytes(gzip.compress(raw,mtime=0))
    elif target.read_text()!=body or gzip.decompress(banks.read_bytes())!=raw:
        raise SystemExit("Capacity calibration differs")
    print("Verified every location, both residual donors and the one shared receiving register.")

