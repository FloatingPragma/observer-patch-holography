"""Original-start joint records for the native neutral source and charged-role target."""
import argparse
from hashlib import sha256
import json
from pathlib import Path

import numpy as np
from scipy.stats import beta

from model.candidate_laws.mamenas_visser import candidate as law
from model.executable_model import cell
from ...row_02.retained_stock import __main__ as family
from ...row_02.retained_stock.instrument import carry
from ...row_09.current_attachment.__main__ import actual_source, SWAP
from ...row_09.native_energy_transfer.__main__ import references

HERE = Path(__file__).resolve().parent
N = 2**25
MODES = ("lower", "axial", "upper", "opposite")
I = np.eye(6)
SIGNS = (1, -1)


def bank(rng, weights, n):
    p = np.asarray(weights, dtype=float)
    if p.min() < -1e-12 or abs(p.sum()-1) > 1e-10:
        raise ValueError("Incomplete original-start outcomes")
    weights = np.rint(p.clip(0)*1e13).astype(np.int64)
    weights.flat[np.argmax(weights)] += 10**13 - weights.sum()
    return rng.multinomial(n,weights.ravel()/1e13).reshape(p.shape)


def limits(hits, attempts):
    # Bonferroni over both stations and the reported stage/receiver comparisons.
    tail = .01/(2*2048)
    return np.array([0 if hits == 0 else beta.ppf(tail,hits,attempts-hits+1),
                     1 if hits == attempts else beta.isf(tail,hits+1,attempts-hits)])


def contact(edge, incoming, tag, modes, cut=False):
    """Sign × outgoing line (or sector-one) × target address (or sector-one)."""
    assert edge in cell().seams
    x = np.kron(incoming,I[:,tag])
    line = np.column_stack([modes,I[:,3:]])
    table = np.zeros((2,4,4))
    for i,s in enumerate(SIGNS):
        branch = (x+s*SWAP@x)/2 if not cut else (x if i==0 else 0*x)
        ops = law.pair_kraus(law.seam_kraus(edge,0 if i==0 else np.sqrt(2)))
        for k in ops:
            amplitude = line.conj().T @ (k@branch).reshape(6,6)
            prob = abs(amplitude)**2
            table[i,:3,:3] += prob[:3,:3]
            table[i,3,:3] += prob[3:,:3].sum(axis=0)
            table[i,:3,3] += prob[:3,3:].sum(axis=1)
            table[i,3,3] += prob[3:,3:].sum()
    np.testing.assert_allclose(table.sum(),1,atol=1e-12)
    return table


def prepare(rng, emission, middle, amplitudes):
    daughters = bank(rng,emission,N)
    transfers = bank(rng,amplitudes,int(daughters[6+middle]))
    return {"family_outcomes":daughters.tolist(),"angular_then_address_transfers":transfers.tolist(),
            "ready":int(transfers[:,1,:,1].sum())}


def run():
    _,stocks,order,_ = family.sources()
    terminal,middle,_ = order
    emission = stocks["independent_charts"][2]
    (modes,_), (other,_) = references()[0]
    standards = [*modes.T,other[:,0]]
    # The outcomes in each delivery are sign and move bit. Check the map on the
    # entire address space, including an arbitrary entangled spectator.
    weights = []
    for edge in ((5,9),(0,5)):
        out = np.zeros((2,2))
        for i,s in enumerate(SIGNS):
            for moved in (0,1):
                m = carry(edge,s,bool(moved))
                scalar = np.trace(m)/3
                np.testing.assert_allclose(m,scalar*np.eye(3),atol=1e-12)
                out[i,moved] = abs(scalar)**2
        weights.append(out)
    handoff = np.einsum("ab,cd->abcd",*weights)
    remaining, admission, actual, source = actual_source("emitted")
    np.testing.assert_allclose(actual,np.outer(modes[:,2],modes[:,2].conj()),atol=1e-12)
    # A rank-one source effect pins the admitted material after either source sign.
    for index in range(2):
        assert abs(source[index,1,2]-admission[index])<1e-12
    all_stations=[]
    for seed in (241131,241139):
        rng=np.random.default_rng(seed)
        ready_cal = prepare(rng,emission,middle,handoff)
        input_cal = bank(rng,source,N)
        cprep = limits(ready_cal["ready"],N)
        cemit = limits(input_cal[:,1,2].sum(),N)
        calibrations = {}
        for edge in ((1,5),(1,7)):
            calibrations[str(edge)] = {
                name:bank(rng,contact(edge,v,middle,modes),N).tolist()
                for name,v in zip(MODES,standards,strict=True)}
        def standard(edge, name):
            return np.asarray(calibrations[str(edge)][name])
        ctarget = limits(standard((1,5),"upper")[:,:,terminal].sum(),N)
        # Axial incoming blank + middle tag is the forward parent preparation.
        channel = limits(standard((1,5),"axial")[:,2,terminal].sum(),N)
        creceiver = limits(standard((1,7),"upper")[:,:,terminal].sum(),N)
        inverse_prediction = cprep*cemit*ctarget
        forward_prediction = cprep*channel*creceiver
        inv = prepare(rng,emission,middle,handoff)
        source_counts = bank(rng,source,inv["ready"])
        inv["emitter"] = source_counts.tolist()
        inv_joint = [bank(rng,contact((1,5),modes[:,2],middle,modes),int(n))
                     for n in source_counts[:,1,2]]
        inv["receiver_by_source_sign"] = np.asarray(inv_joint).tolist()
        inverse_count = int(np.asarray(inv_joint)[:,:,:,terminal].sum())
        forward = prepare(rng,emission,middle,handoff)
        primary = bank(rng,contact((1,5),modes[:,1],middle,modes),forward["ready"])
        forward["source"] = primary.tolist()
        # Terminal line projection leaves that measured mode at port 1. Forward
        # every resolved branch, including nonterminal daughters and every sign.
        joined = np.zeros((*primary.shape,2,4,4),dtype=np.int64)
        for i,k,j in zip(*primary.nonzero()):
            joined[i,k,j] = bank(rng,contact((1,7),standards[k],middle,modes),int(primary[i,k,j]))
        forward["receiver_by_source_outcome"] = joined.tolist()
        forward_count = int(joined[:,2,terminal,:,:,terminal].sum())
        controls = {"cut":bank(rng,contact((1,5),modes[:,2],middle,modes,True),N).tolist(),
                    "reversed_target":bank(rng,contact((1,5),modes[:,2],terminal,modes),N).tolist()}
        results={}
        for name,pred,hits in (("neutral_to_terminal",inverse_prediction,inverse_count),
                               ("terminal_upper_terminal",forward_prediction,forward_count)):
            ci=limits(hits,N)
            assert max(ci[0],pred[0])<=min(ci[1],pred[1])
            results[name]=dict(prediction=pred.tolist(),count=hits,observed=ci.tolist())
        all_stations.append(dict(seed=seed,preparation_calibration=ready_cal,
                                 source_calibration=input_cal.tolist(),calibrations=calibrations,
                                 inverse=inv,forward=forward,controls=controls,results=results))
    return {"starts":N,"role_order":order,"chart":"independent_charts","source_files":{
        str(p.relative_to(HERE.parents[1])):sha256(p.read_bytes()).hexdigest()
        for p in (family.HERE/"results.json", HERE.parents[1]/"row_09/current_attachment/results.json")},
        "stations":all_stations}


if __name__=="__main__":
    parser=argparse.ArgumentParser()
    parser.add_argument("--write",action="store_true")
    args=parser.parse_args()
    data=run()
    text=json.dumps(data,separators=(",",":"),allow_nan=False)+"\n"
    path=HERE/"counts.json"
    if args.write:
        path.write_text(text)
    elif path.read_text()!=text:
        raise SystemExit("Archived counts differ")
    for station in data["stations"]:
        print(station["results"])
