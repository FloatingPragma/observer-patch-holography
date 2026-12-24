"""An angle bound for the direct modular interpretation of a returned signal."""
import json
from typing import NamedTuple

import numpy as np

from ..unison_loom import reader
from . import charged_flight as cf, clock, launch_return


class Panel(NamedTuple):
    signs: np.ndarray
    paths: np.ndarray
    depth: np.ndarray


def sample(key):
    """Eligible free turns start at a home witnessing one of the tested relays."""
    info, _, signs, diff, choice = launch_return.records(key)
    station = launch_return.station(info, reader.layout(info), choice)
    d = station.depth
    eligible = (station.reach == d) & (d >= 1) & (d <= 3) & (2*d < len(diff))
    nearest = np.where(eligible, d, 4)[np.array(info["faces"])].min(axis=1)
    rows = clock.design(info, diff, signs[:clock.STOP])
    tracks, _ = cf.traces(info, signs)
    tracks = tracks[tracks["write"] <= clock.STOP]
    for k, field in (("end", "receiver"), ("write", "write"), ("plus", "plus"), ("age", "age")):
        if not np.array_equal(tracks[k], rows[field]):
            raise ValueError("unmatched clock reading")
    depth = nearest[tracks["origin"]]
    use = depth <= 3
    return Panel(rows[use], tracks[use], depth[use])


def envelope(rows, count):
    """Enclose the plus probability on every prefix of [0, LOW]."""
    center = (np.arange(count)+.5)*clock.LOW/count
    k = np.arange(rows["age"].max()+1)
    a = rows["poly"][:, :len(k)]
    wave = np.exp(-1j*np.outer(k, center))
    carrier = clock.RHO*rows["age"][:, None]
    high = rows["high"][:, None]*np.exp(-1j*carrier*center)
    amp = a @ wave+high
    derivative = (-1j*a*k) @ wave-1j*carrier*high
    p = abs(amp)**2
    slope = 2*(derivative*amp.conj()).real
    half = clock.LOW/(2*count)
    radius = abs(slope)*half+2*(carrier*half/2)**2+1.e-10
    lo = np.minimum.accumulate(np.maximum(0., p-radius), axis=1)
    hi = np.maximum.accumulate(np.minimum(1., p+radius), axis=1)
    return lo, hi


def bets(rows, depth, fractions, count=512):
    """Bet on ordinary Spindle only when every allowed rate predicts otherwise."""
    nominal = abs(clock.amplitude(rows, clock.LOW, clock.LOW*clock.RHO))**2
    if not np.all((nominal > 0) & (nominal < 1)):
        raise ArithmeticError("singular nominal forecast")
    scores = []
    lo, hi = envelope(rows, count)
    i = np.arange(len(rows))
    for f in fractions:
        top = .663*np.log(3)/(2*np.pi*f*depth)
        cell = np.minimum(count-1, np.floor(top*count/clock.LOW).astype(int))
        q = np.clip(nominal, lo[i, cell], hi[i, cell])
        q[top >= clock.LOW] = nominal[top >= clock.LOW]
        if not np.all((q > 0) & (q < 1)):
            raise ArithmeticError("singular comparison")
        plus = np.log(nominal/q)
        minus = np.log((1-nominal)/(1-q))
        scores.append((np.where(rows["plus"], plus, minus), np.maximum(plus, minus)))
    return np.stack(scores)


def summary(scores, homes, use, threshold):
    """Allow k arbitrary trials, even with no rate model on those trials."""
    sums = scores[:, 0, use].sum(axis=1)
    # Subtract the k largest possible log factors, regardless of observed sign.
    worst = np.sort(scores[:, 1, use], axis=1)[:, ::-1]
    penalties = np.column_stack((np.zeros(len(sums)), np.cumsum(worst, axis=1)))
    minimum = np.sum(sums[:, None]-penalties > threshold, axis=1)
    return dict(count=int(use.sum()), homes=len(np.unique(homes[use])),
                gain=sums.tolist(), exceptions=minimum.tolist())


FRACTIONS = (1., .5, .25, 1/6, .125, .1)


def report():
    by_key = {k:sample(k) for k in cf.bookings()}
    rows, tracks, depth = [np.concatenate(a) for a in zip(*by_key.values(), strict=True)]
    addresses = np.concatenate([p.paths["origin"]+320*i for i, p in enumerate(by_key.values())])
    retained = tracks["opening"] == tracks["closing"]
    charged = retained & (tracks["opening"] != 0)
    fresh = rows["age"] == 1
    groups = dict(all=np.ones(len(rows), bool), fresh=fresh, charged=charged,
                  fresh_charged=fresh & charged, vacancy=charged & (tracks["opening"] == -1),
                  double=charged & (tracks["opening"] == 1), still=tracks["hops"] == 0)
    # Chunk the trigonometric calculation independently of history length.
    trials = np.concatenate([bets(rows[i:i+256], depth[i:i+256], FRACTIONS)
                             for i in range(0, len(rows), 256)], axis=2)
    threshold = np.log(20*(len(groups)*len(FRACTIONS)+8))+1.e-6
    panels = {k:summary(trials, addresses, use, threshold) for k, use in groups.items()}
    return dict(fractions=FRACTIONS, threshold=float(threshold), depths=np.bincount(depth).tolist(),
                histories={k:len(p.signs) for k, p in by_key.items()}, panels=panels)


if __name__ == "__main__":
    print(json.dumps(report(), indent=2, allow_nan=False))
