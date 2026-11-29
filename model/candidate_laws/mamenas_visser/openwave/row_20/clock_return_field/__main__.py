"""Read local sign, return-to-zero and retained-marker coincidences at the same age."""
import hashlib
import math
from pathlib import Path

import numpy as np

from model.executable_model import cell, federation
from ...clock_readout import run_cli
from ..comparison_green.instrument import meter, one_contact
from .field import forward, square_control, two_point

HERE = Path(__file__).resolve().parent
DESIGN_HASH = "3b838ec3c5a7bf6139283a4d0adf8c89b14b72eb121db4912cbb1a501f3160d8"
SHOTS, FAMILY = 2**52, 32768
SEEDS = (200731, 200732)


def bound(k):
    f = k/SHOTS
    l = math.log(2*FAMILY/.01)/SHOTS
    a, c = math.sqrt(2*l), 2*l/3
    low = (max(0., math.sqrt(a*a+4*max(0., f-c))-a)/2)**2
    high = ((math.sqrt(a*a+4*(f+c))+a)/2)**2
    return np.array([max(0.,low-4e-15), min(1.,high+4e-15)])


def diff(x, y):
    return np.array([x[0]-y[1], x[1]-y[0]])


def quotient(x, y):
    if y[0] <= 0:
        raise ArithmeticError("unresolved response calibration or first drop")
    values = [a/b for a in x for b in y]
    return np.array([min(values), max(values)])


def multinomial(rng, probabilities, n=SHOTS):
    p = np.array(probabilities, dtype=float)
    if p.min() < -3e-14 or abs(p.sum()-1)>3e-13:
        raise ArithmeticError("invalid local probability")
    p = np.maximum(p, 0)
    return rng.multinomial(n, p/p.sum()).tolist()


def calibrate(rng):
    edge = (0,1)
    dark = meter(edge)[:,0,1]
    dark_counts = [multinomial(rng, [q,1-q]) for q in dark]
    gain = diff(bound(dark_counts[1][0]), bound(dark_counts[0][0]))
    # Read the same native sign effects on two separately prepared rank-one stocks.
    sign = {name: one_contact(edge, a,b, "retained").sum(axis=1)
            for name,a,b in (("opposite",0,1),("same",0,0))}
    tables = {name: multinomial(rng, np.outer(chances,chances).ravel())
              for name,chances in sign.items()}
    if not (np.allclose(sign["opposite"],[.5,.5],rtol=0,atol=1e-14) and
            np.allclose(sign["same"],[1,0],rtol=0,atol=1e-14)):
        raise ArithmeticError("declared local clock is not calibrated")
    for c,expected in zip(tables["opposite"],[.25]*4,strict=True):
        lo,hi = bound(c)
        if not lo<=expected<=hi: raise ArithmeticError("two-sign calibration")
    paths = []
    for _ in range(4):
        counter, path = 0, []
        for _ in range(24):
            a,b = (1-2*rng.choice(2, p=sign["opposite"]) for _ in range(2))
            counter += (a+b)//2
            path.append([int(a),int(b),int(counter)])
        paths.append(path)
    return {"dark_other_by_tag": dark_counts, "gain_99": gain.tolist(),
            "two_clock_sign_counts_pp_pm_mp_mm": tables, "signed_counter_histories": paths}, dark, gain


def bank(rng, total, return_prob, joint, dark):
    """Keep every clock gate result, including both complementary local detector outcomes."""
    ret_dark = dark[0]*return_prob + (dark[1]-dark[0])*joint
    all_dark = dark[0] + (dark[1]-dark[0])*total
    def sample(ret, all_hits):
        parts = [ret,return_prob-ret,all_hits-ret,1-return_prob-all_hits+ret]
        return multinomial(rng, parts)
    return {"sector": sample(joint, total), "clock": sample(ret_dark, all_dark)}


def fit(bounds, vals, radii):
    a,b,h = radii
    k = (1/b-1/h)/(1/a-1/b)
    # V_h -(1+k) V_b + k V_a.
    margin = diff(bounds[h]+k*bounds[a], (1+k)*bounds[b])
    nominal = two_point(vals, radii)
    drop = diff(bounds[a], bounds[b])
    return {**nominal, "held_difference_99": margin.tolist(),
            "held_difference_over_drop_99": quotient(margin,drop).tolist() if drop[0]>0 else None,
            "compatible": bool(margin[0] <= 0 <= margin[1])}


def board_banks(board, model, rng, dark, gain):
    n, alpha, age = board.n, model["alpha"], model["age"]
    blank = 1/n
    d = int(max(model["labels"]))
    scales = {"ungated": alpha*age, "returned": math.sqrt(alpha)*age, "drift": math.sqrt(alpha)*age}
    measures = {name: [] for name in scales}
    values = {name: [] for name in scales}
    shells = []
    for r in range(d+1):
        take = model["labels"]==r
        U, G = (model["fields"][name][take].mean() for name in ("ungated","returned"))
        start = (1. if r==0 else 0.)-blank
        j_signal = G/scales["returned"]
        overall = U/scales["ungated"]
        return_prob = model["returns"]
        pairs, readouts = {}, {}
        for key, ret, joint_diff in (("fair",return_prob,j_signal), ("drift",1/age,start/age)):
            pairs[key] = [bank(rng,blank+overall,ret,ret*blank+joint_diff,dark),
                          bank(rng,blank,ret,ret*blank,dark)]
        for name, branch in (("ungated","fair"),("returned","fair"),("drift","drift")):
            count_pair = pairs[branch]
            readouts[name] = {}
            for which in ("clock","sector"):
                counts = [b[which][0]+(b[which][2] if name=="ungated" else 0) for b in count_pair]
                raw = diff(*[bound(c) for c in counts])
                decoded = (quotient(raw,gain) if which=="clock" else raw)*scales[name]
                readouts[name][which+"_99"] = decoded.tolist()
            expected = {"ungated":U,"returned":G,"drift":math.sqrt(alpha)*start}[name]
            if not all(v[0]<=expected<=v[1] for v in readouts[name].values()):
                raise ArithmeticError(f"missed finite field {board.cells} {r} {name}")
            measures[name].append(np.asarray(readouts[name]["clock_99"]))
            values[name].append(expected)
        shells.append({"r":r,"ports":int(sum(take)),"source_reference_banks": pairs,
                       "estimates":readouts,
                       "finite_fields":{key: val[-1] for key,val in values.items()},
                       "stationary_fields":{key: v[take].mean() for key,v in model["stationary"].items()}})
    near = (1,2,3)
    far = (d//4,round(3*d/8),2*(d//4)) if board.cells>1 else near
    tests = {name:{reg:fit(measures[name],values[name],rr) for reg,rr in (("near",near),("far",far))}
             for name in ("ungated","returned")}
    return {"cells":board.cells,"ports":board.n,"menu":model["menu"],"max_hops":d,"age":age,
            "fair_return_probability":model["returns"],"drift_return_probability":1/age,
            "green_comparison":model["comparison"],"shells":shells,"tests":tests}


def run():
    """Recover the gated and ungated finite shell fields and test their held inverse-hop readings."""
    if hashlib.sha256((HERE/"DESIGN.md").read_bytes()).hexdigest()!=DESIGN_HASH:
        raise ValueError("changed registered design")
    boards = [cell(), *(federation(i) for i in range(3))]
    measurements = [forward(b) for b in boards]
    labs = []
    for seed in SEEDS:
        rng = np.random.default_rng(seed)
        reference,dark,gain = calibrate(rng)
        panels = [board_banks(b,v,rng,dark,gain) for b,v in zip(boards,measurements,strict=True)]
        labs.append({"seed":seed, "calibration":reference,"boards":panels})
    root = HERE.parents[5]
    paths = [HERE/"DESIGN.md",HERE/"__main__.py",HERE/"field.py",
             HERE.parent/"comparison_green/instrument.py", HERE.parent/"comparison_green/results.json",
             HERE.parent/"experiment.py",HERE.parents[2]/"candidate.py",
             root/"model/executable_model/carrier.py",
             *(root/"model/executable_model/carriers"/f"FEDERATION_LEVEL{i}.npz" for i in range(3))]
    return {"schema":"mv20.screen_return_clock.v1", "shots":SHOTS, "statistical_family":FAMILY,
            "seeded":True, "source_sha256":{str(k.relative_to(root)):hashlib.sha256(k.read_bytes()).hexdigest()
                                            for k in paths},
            "outcome_order":["returned_seen","returned_other","away_seen","away_other"],
            "summary":[{str(r["cells"]):r["tests"] for r in lab["boards"]} for lab in labs],
            "external_square_sheet":square_control(),"labs":labs}


if __name__ == "__main__":
    run_cli(__file__,run)
