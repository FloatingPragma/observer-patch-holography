"""What phase survives any opposite twists at a measured exchange?"""
from itertools import product
import json

import numpy as np

from ..chime import sphere
from . import exchange, travel
from .charge_choice import booking
from .law import HERE

RATE = json.loads((HERE/"clock_fit.json").read_bytes())["calibration"]["theta"]
BITS = np.array(list(product([0, 1], repeat=2)))


def panel():
    """Put the hand carrying the surviving charge first in each pair."""
    records = []
    counts = {}
    for key in travel.KEYS:
        info, _, signs, receipts = booking(key)
        raw, _, _, _, hops, d = travel.prep(key)
        cert = json.loads((HERE/"exchange_calibration.json").read_bytes())[key]
        if (len(d) != cert["count"] or max(d["write"]) != cert["through"]
                or not 0 <= cert["error"] <= 1.e-9):
            raise ValueError("outside checked transport")
        pairs = exchange.reciprocal(d)
        if not np.all(hops[pairs] == 1):
            raise ValueError("more than one crossing")
        y = d[pairs]
        s = y["write"]-1
        if not np.array_equal(signs[s, y["end"]] > 0, y["plus"]):
            raise ValueError("unmatched output")
        codes = sphere._codes(info).reshape(len(info["faces"]), -1, 3)
        opening = raw.stock[s, y["origin"]]-1
        closing = (codes[y["end"], s, -1].astype(int)//3 % 3)-1
        keep = (np.sum(opening != 0, axis=1) == 1) & np.all(opening == closing, axis=1)
        idx = np.argsort(opening[keep] == 0, axis=1)
        out = np.take_along_axis(y[keep], idx, axis=1)
        charge = opening[keep].sum(1)
        counts[key] = dict(active=receipts[0]["active_sha256"], total=len(y), used=len(out),
                           vacancy=witnesses(out[charge < 0]), double=witnesses(out[charge > 0]),
                           minus=int((charge < 0).sum()), plus=int((charge > 0).sum()))
        records.append(out)
    return np.vstack(records), counts


def witnesses(d):
    """Two pairs of equal ages for each of the three phase sums."""
    out = {}
    for ages in [(1, 1), (1, 2), (2, 2)]:
        ix = np.flatnonzero((d["age"] == ages).all(axis=1) & (abs(d["cross"]) > .01).all(axis=1))
        z = d["cross"][ix]*np.exp(-1j*np.pi*d["age"][ix]/6)
        ratio = z / np.conj(z)
        one = np.ones(len(ix))
        roots = np.column_stack([one, ratio, ratio.prod(axis=1)])
        for k, r in enumerate(roots[:-1]):
            dist = abs(r[:,None]-roots[k+1:,None,:])
            dist[:,0,0] = 3
            sep = dist.min(axis=(1,2))
            if len(sep) and max(sep) > .005:
                j = int(np.argmax(sep))
                ids = ix[[k,k+1+j]]
                out[str(ages)] = dict(margin=float(sep[j]),
                    rows=[[int(a[0]["write"]), int(a[0]["origin"]), int(a[0]["end"])] for a in d[ids]])
                break
    return out


def support(z, u, v, lo, hi):
    """Support in direction (u,v). The sum of both phases lies in [lo,hi]."""
    if np.any(np.asarray(lo) > np.asarray(hi)):
        raise ValueError("reversed phase interval")
    phase = np.angle(z.prod(axis=1))
    low = (phase-hi)[:, None]
    high = (phase-lo)[:, None]
    turn = 2*np.pi
    a = u*abs(z[:, 0:1])
    b = v*abs(z[:, 1:2])
    ends = np.cos(low), np.cos(high)
    top = np.where(np.ceil((low-1.e-12)/turn) <= np.floor((high+1.e-12)/turn),
                   1., np.maximum(*ends))
    bottom = np.where(np.ceil((low-np.pi-1.e-12)/turn) <= np.floor((high-np.pi+1.e-12)/turn),
                      -1., np.minimum(*ends))
    c = np.where(a*b > 0, top, bottom)
    return np.sqrt(np.maximum(0., a*a+b*b+2*a*b*c))+1.e-7


def instrument(d, lo, hi, directions=32, *, rate=RATE):
    """Choose one supporting line and a nonnegative stake without using signs."""
    a, z = d["offset"], d["cross"]
    q = a+(z*np.exp(-1j*rate*d["age"])).real
    theta = np.arange(directions)*2*np.pi/directions
    u, v = np.cos(theta)[None, :], np.sin(theta)[None, :]
    cap = u*a[:, 0:1]+v*a[:, 1:2]+support(z, u, v, lo, hi)
    edge = u*q[:, 0:1]+v*q[:, 1:2]-cap
    var = u*u*q[:, 0:1]*(1-q[:, 0:1])+v*v*q[:, 1:2]*(1-q[:, 1:2])
    j = np.argmax(edge/np.maximum(np.sqrt(var), 1.e-10), axis=1)
    w = np.column_stack([u[0, j], v[0, j]])
    cut = cap[np.arange(len(j)), j]
    pay = w@BITS.T-cut[:, None]
    target = np.where(BITS, q[:, None, :], 1-q[:, None, :]).prod(axis=2)
    left = np.zeros(len(q))
    right = (1-1.e-8)/np.maximum(-pay.min(axis=1), 1.e-8)
    for _ in range(24):
        x = (left+right)/2
        diff = (target*pay/(1+x[:, None]*pay)).sum(axis=1)
        left = np.where(diff > 0, x, left)
        right = np.where(diff <= 0, x, right)
    return w, cut, left


def score(d, lo, hi, directions=32, *, rate=RATE):
    w, cut, stake = instrument(d, lo, hi, directions, rate=rate)
    observed = np.log1p(stake*((d["plus"]*w).sum(axis=1)-cut))
    broad = (d["offset"]*w+abs(d["cross"]*w)).sum(axis=1)+1.e-7
    tax = np.log1p(stake*np.maximum(0., broad-cut))
    return observed, tax


def sweep(d, extra=0., cells=64):
    """Common silent rate anywhere on the circle. Free relative angle per pair."""
    quiet = d["age"].sum(axis=1)-2
    result = []
    step = 2*np.pi/cells
    for i in range(cells):
        value, tax = score(d, quiet*step*i-extra, quiet*step*(i+1)+extra)
        result.append(value.sum()-np.cumsum(np.r_[0., np.sort(tax)[::-1]]))
    return np.min(result, axis=0)


def segments(value):
    """Cover, in radians, for the complement of a size .001 test."""
    keep = np.flatnonzero(value < np.log(1000)+1.e-6)
    step = 2*np.pi/len(value)
    return [[float(x[0]*step), float((x[-1]+1)*step)]
            for x in np.split(keep, np.flatnonzero(np.diff(keep) > 1)+1) if len(x)]


def common(d, cells=256):
    age = d["age"].sum(axis=1)
    step = 2*np.pi/cells
    return segments(np.array([score(d, age*step*i, age*step*(i+1))[0].sum()
                              for i in range(cells)]))


def two_rates(d, cells=96):
    """Separate the silent rate from the sum in the last write."""
    quiet = d["age"].sum(axis=1)-2
    step = 2*np.pi/cells
    result = np.empty((cells, cells))
    for i in range(cells):
        prior = quiet*i
        for j in range(cells):
            result[i, j] = score(d, (prior+j)*step, (prior+quiet+j+1)*step)[0].sum()
    return dict(silent=segments(result.min(axis=1)), final_sum=segments(result.min(axis=0)))


def collect(full=False):
    d, counts = panel()
    charged = d[d["age"][:, 0] == 1]
    fresh_pair = charged[charged["age"][:, 1] == 1]
    quiet = (d["age"].sum(axis=1)-2)*RATE
    summary = dict(records=counts, common=common(d), fresh=len(charged),
                   no_phase=float(score(d, 0., 0.)[0].sum()),
                   waiting=sweep(d)[:11].tolist(), small_sum=float(sweep(d, .1)[0]),
                   fresh_wait=float(sweep(charged)[0]),
                   two_fresh=dict(count=len(fresh_pair),
                                  zero=float(score(fresh_pair, 0., 0.)[0].sum())),
                   later=float(sweep(d[d["write"][:, 0] > 1])[0]),
                   omit_first_history=float(sweep(d[counts[travel.KEYS[0]]["used"]:])[0]),
                   one_moving=float(score(d, quiet, quiet+RATE)[0].sum()))
    if full:
        summary["two_rates"] = two_rates(d)
    return summary


if __name__ == "__main__":
    import argparse
    parser = argparse.ArgumentParser()
    parser.add_argument("--full", action="store_true", help="include the full two-rate cover")
    print(json.dumps(collect(parser.parse_args().full), indent=2, allow_nan=False))
