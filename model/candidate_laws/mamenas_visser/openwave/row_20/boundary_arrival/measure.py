"""First-arrival records predict a finite-window mechanical work difference."""
import argparse
from hashlib import sha256
import json
from math import log, sqrt
from pathlib import Path

import numpy as np

from model.executable_model import federation
from ..charge_transfer import __main__ as charge
from ..comparison_green.instrument import occupation, schedule
from ..return_leg_field.trajectories import equipment

HERE = Path(__file__).resolve().parent
S, R = 0, 156
PORTS = (1, 25, 50)
AGE = 4096
SHOTS = 2**25
STEP = 128
EPS = sqrt(log(2 * 64 / .002) / (2 * SHOTS))


def probability(count):
    p = count / SHOTS
    return [p, max(0, p-EPS), min(1, p+EPS)]


def race(start, block, rng):
    """Bin first arrivals by each block of 128 offers, retaining all original launches."""
    p = start.copy()
    live = SHOTS
    total_s = 0
    bins = []
    while live:
        p = p @ block
        weights = [p[S], p[R], np.delete(p, [S, R]).sum()]
        weights = np.asarray(weights) / sum(weights)
        s, r, live = map(int, rng.multinomial(live, weights))
        bins.append([s, r])
        total_s += s
        p[[S,R]] = 0.
        if live:
            p /= p.sum()
    assert sum(s+r for s,r in bins) == SHOTS
    return {"blocks":bins, "source_first":probability(total_s)}


def paths(board, rng):
    partners, *_ = equipment(board)
    loc = np.repeat([25,50],1024)
    home = np.full(len(loc), -1)
    ticks = np.zeros(len(loc),int)
    while np.any(home < 0):
        ids = np.flatnonzero(home < 0)
        k = rng.integers(len(partners),size=len(ids))
        coin = rng.integers(2,size=len(ids))
        loc[ids] = np.where(coin, partners[k,loc[ids]],loc[ids])
        ticks[ids] += 1
        done = ids[(loc[ids]==S)|(loc[ids]==R)]
        home[done] = loc[done]
    return {str(p):{"source_first":int(sum(home[i:i+1024]==S)),
                    "reference_first":int(sum(home[i:i+1024]==R)),
                    "total_ticks":int(sum(ticks[i:i+1024]))}
            for p,i in ((25,0),(50,1024))}


def acquire():
    board = federation(0)
    menu = schedule(board)
    k = len(menu)
    step = np.eye(board.n)-board.laplacian().toarray()/(2*k)
    delayed = np.linalg.matrix_power(step,AGE)
    absorbing = step.copy()
    absorbing[[S,R]] = np.eye(board.n)[[S,R]]
    block = np.linalg.matrix_power(absorbing,STEP)
    original_bytes = (HERE.parent/"single_source_axes/records.json").read_bytes()
    original = json.loads(original_bytes)
    assert original["source"] == S and original["reference"] == R and original["ages"] == AGE
    output = []
    for seed, old in zip((201941,201953), original["stations"], strict=True):
        rng = np.random.default_rng(seed)
        cohorts, g = {}, {}
        for p in PORTS:
            early = race(np.eye(board.n)[p],block,rng)
            late = race(delayed[p],block,rng)
            cohorts[str(p)] = {"early":early,"late":late}
            g[p] = charge.minus(early["source_first"],late["source_first"])
        escape = race(step[S],block,rng)
        esc = charge.minus([1,1,1],escape["source_first"])
        dg = charge.minus(g[50],g[25])
        absolute = charge.product(old["source_charge"]["in_unit"],
                                  charge.times(charge.ratio(dg,esc),1/(2*k)))
        # Original near-site shape and gain. The only new factors are boundary counts.
        shape = 1 - 2/old["range_records"][str(R)][1][0]
        near_norm = charge.product(charge.times(old["gain"],shape),charge.ratio(dg,g[1]))
        witnesses = paths(board,rng)
        for p in (25,50):
            assert abs(witnesses[str(p)]["source_first"]/1024-cohorts[str(p)]["early"]["source_first"][0]) < .075
        # Forecasts now fixed. Acquire fresh independent work on the two receivers.
        avg,_ = occupation(board,[S,R],AGE,menu)
        readings = {}
        for p in (25,50):
            signals = [charge.remote(float(avg[p,a]+avg[p,b]/3),rng) for a,b in ((0,1),(1,0))]
            val = charge.times(charge.ratio(charge.minus(signals[0]["work_in_bins"],signals[1]["work_in_bins"]),
                                           old["positive_unit"]["raw"]["work_odd"]),AGE/(2*k))
            readings[str(p)] = {"reading":val,"banks":[s["work_clock"] for s in signals]}
        work = charge.minus(readings["50"]["reading"],readings["25"]["reading"])
        output.append(dict(seed=seed,cohorts=cohorts,escape=escape,directed_contrast=dg,
                           preexisting_source_prediction=absolute,original_gain_prediction=near_norm,
                           individual=witnesses,work=readings,work_difference=work))
    return dict(shots=SHOTS,block_size=STEP,original_sha256=sha256(original_bytes).hexdigest(),stations=output)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--write",action="store_true")
    args = parser.parse_args()
    content = json.dumps(acquire(),indent=2,allow_nan=False)+"\n"
    path = HERE/"records.json"
    if args.write:
        path.write_text(content)
    elif content != path.read_text():
        raise SystemExit("Archived records differ")
