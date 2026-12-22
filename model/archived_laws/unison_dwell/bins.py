"""Replay Counter control decisions with a finite alphabet on received measurements."""
import argparse
import json
from pathlib import Path

import numpy as np

from ..unison.round_screen import geometry, law, receive
from . import counter, read, source
from .law import busy


SCALE = 2**12
LIMIT = 2**20
OFFSET = LIMIT*SCALE
# Round the positive boundary upward to the least binary64 value
# satisfying the controller's squared comparison. sqrt(6) rounds down.
THRESHOLD = np.nextafter(2/np.sqrt(2*law.S), np.inf)
LOW, HIGH = -THRESHOLD, THRESHOLD
# Start at 1. Slot 0 is underflow. Split only the two rate cells.
LO_CELL, HI_CELL = int(np.floor(LOW*SCALE)), int(np.floor(HIGH*SCALE))


def encode(values, rate=False):
    v = np.asarray(values, dtype=np.float64)
    if not np.isfinite(v).all():
        raise ValueError("nonfinite report")
    code = np.floor(np.clip(v, -LIMIT, LIMIT)*SCALE).astype(np.int64)+OFFSET+1
    code = np.where(v < -LIMIT, 0, code)
    if rate:
        code += (v > LOW).astype(np.int64)
        code += (v >= HIGH).astype(np.int64)
    return code


def restore(code, rate=False):
    """Cell representative. The tails retain only a decision, no calibrated reading."""
    slot = np.asarray(code, dtype=np.int64)-OFFSET-1
    if not rate:
        return (slot+0.5)/SCALE
    lower = LO_CELL/SCALE
    upper = HI_CELL/SCALE
    result = (slot+0.5-(slot>LO_CELL)-(slot>HI_CELL+1))/SCALE
    for index, value in [(LO_CELL,(lower+LOW)/2), (LO_CELL+1,(LOW+lower+1/SCALE)/2),
                         (HI_CELL+1,(upper+HIGH)/2), (HI_CELL+2,(HIGH+upper+1/SCALE)/2)]:
        result = np.where(slot == index, value, result)
    return result


def trial(folder):
    log, tape, signs, receipts = read.receive(folder)
    if (0 in log["final_loads"] and 2 in log["final_loads"]) or tape["rate"][:,:,3].any():
        raise ValueError("bad stop or launch")
    T = log["passes"]
    if not 0 < T <= 256:
        raise ValueError("expected observed runs inside the cap")
    r = tape["rate"][:,:,1]
    measurements = dict(mean=(tape["lo"]+tape["hi"])/2,
                        contrast=np.sqrt(law.S)*(tape["lo"]-tape["hi"])/2,
                        close=tape["close"], first=tape["rate"][:,:,0],
                        rate=r, last=tape["rate"][:,:,2])
    detail = {}
    for k,v in measurements.items():
        codes = encode(v, k=="rate")
        max_code = 2*OFFSET+1+2*(k=="rate")
        if np.any(codes<0) or np.any(codes>max_code):
            raise ValueError("code outside alphabet")
        tails = (codes==0) | (codes==max_code)
        detail[k] = dict(samples=v.size, tails=int(tails.sum()), peak=float(np.max(np.abs(v))))
    contrast = restore(encode(measurements["contrast"]))
    binned = restore(encode(r, True), True)
    if np.any((contrast>0) != (tape["lo"]>tape["hi"])):
        raise ValueError("changed sign")
    if not np.array_equal(busy(binned), busy(r)):
        raise ValueError("changed trigger")
    c = geometry.chart(log["faces"])
    shares = counter.replay(c, binned)
    if not np.array_equal(shares, counter.replay(c,r)):
        raise ValueError("changed exposure")
    if tape["lab"][0].any() or not np.array_equal(busy(binned[:-1])[:,log['faces']], tape["lab"][1:]):
        raise ValueError("wrong recorded decision")
    flow = receive.loads(log, {k:v for k,v in tape.items() if k!='lab'})[0]
    G,m2 = read.matrices(c)
    _,_,outside = source.paths(log, flow)
    mu, u, cov = flow@G, outside@G, source.first_covariance(G, m2)
    def gain(y):
        return source.comparison(y,mu,u,cov,False)["full_vs_omit_nats"]
    return dict(key=folder.name, receipts=receipts, writes=T, detail=detail,
                signs=contrast.size, decisions=r.size, hand_signs=int((signs!=0).sum()),
                outside_gain_nats=gain(r[0]),
                rounded_gain_nats=None if detail['rate']['tails'] else gain(binned[0]))


def audit(root):
    rows = [trial(root/f'L{l}-{s}') for l,s in counter.FRESH]
    totals = {k:sum(t[k] for t in rows) for k in ('writes','signs','decisions','hand_signs')}
    totals.update({k:sum(v[k] for t in rows for v in t['detail'].values()) for k in ('samples','tails')})
    for key in ('outside_gain_nats','rounded_gain_nats'):
        totals[key] = sum(t[key] for t in rows) if all(t[key] is not None for t in rows) else None
    return dict(runs=rows, totals=totals)


if __name__=="__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("root", type=Path)
    print(json.dumps(audit(ap.parse_args().root), indent=2, allow_nan=False))
