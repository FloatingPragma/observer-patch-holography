"""Cross-calibrate two local frequency meters with tagged colour returns."""

from math import sqrt

import numpy as np

from ..read import Unresolved, intersects
from . import bench, independent, reader

GAP = 7
OBSERVE = 84
THRESHOLD = .1


def pilot(array):
    """Trace of the turn at the other sheet, with the phase dial idle."""
    phase = 2*np.pi*np.arange(array.period)/array.period
    omega = 2*np.arcsin(np.sin((phase-np.pi)/2)/np.sqrt(2))
    basis = np.cos(np.outer(np.arange(3*OBSERVE+2), omega))
    return basis @ np.cos(array.separation*phase)/array.period


def marks(contrasts, size=OBSERVE+1, standard=1.):
    """First resolved threshold crossings on two distinct tag channels."""
    readings = reader.mean(contrasts, (2, size))
    out = []
    if standard <= reader.ERROR:
        raise Unresolved("No gain standard")
    threshold = THRESHOLD*standard
    error = reader.ERROR*(1+THRESHOLD)
    for row in abs(readings):
        hits = np.flatnonzero(row-error > threshold)
        if not len(hits) or np.any(row[:hits[0]]+error >= threshold):
            raise Unresolved("No separated pulse mark")
        out.append(int(hits[0]))
    return np.array(out)


def timing(array, rng, wait=0, gain=1.):
    """Two independent tags. The relay repeats the measured mark after a fixed wait."""
    trace = pilot(array)
    sent = np.array([0, GAP])

    def tagged(events, size):
        return np.stack([np.pad(trace, (i, 0))[:size] for i in events])

    at_r = bench.sample(rng, tagged(sent, OBSERVE+1))
    turns = marks(at_r)+wait
    # L samples at every local count, with odd counts holding the last write.
    back = tagged(turns, len(trace))
    at_l = bench.sample(rng, gain*np.repeat(back, 2, axis=1))
    return dict(send=(19+2*sent).tolist(), incident=at_r, reflected=at_l,
                r_start=73, turn=(73+turns).tolist(), l_start=19,
                standard=bench.sample(rng, [gain]))


def intervals(data):
    sent = np.asarray(data["send"])
    arrived = data["r_start"]+marks(data["incident"])
    turned = np.asarray(data["turn"])
    size = 2*(3*OBSERVE+2)
    raw = data["l_start"]+marks(data["reflected"], size)
    gain = reader.mean(data["standard"], (1,))[0]
    back = data["l_start"]+marks(data["reflected"], size, gain)
    wait = turned-arrived
    if np.min(wait) < 0 or wait[0] != wait[1]:
        raise Unresolved("Variable turnaround")
    l, m, r = (int(t[1]-t[0]) for t in (sent, turned, back))
    if min(l, m, r) <= 0 or l != r:
        raise Unresolved("Nonstationary interval")
    ratio = m/sqrt(l*r)
    half = float(np.mean(back-sent)/2)
    return dict(intervals=[l, m, r], ratio=ratio, raw=float(np.mean(raw-sent)/2),
                wait=int(wait[0]), corrected=half-wait[0]/(2*ratio))


def replay(rng):
    array = bench.Array()
    runs = [timing(array, rng, wait, gain)
            for wait, gain in ((0, 1.), (3, 1.), (0, .7))]
    surveys = [intervals(run) for run in runs]
    scale = surveys[0]["ratio"]

    def weigh(side, unit):
        data = [bench.sample(rng, bench.work(array, word, side, "common", unit)[0])
                for word in independent.WORDS]
        return data, independent.weigh(data, side)["rest"]

    left, x = weigh(1, 1)
    right, y = weigh(-1, 2)
    fault, wrong = weigh(-1, 1)
    return dict(timing=surveys, left=x, right=y, changed=wrong,
                matched=bool(intersects(x, [scale*t for t in y])),
                unchanged=bool(intersects(x, y)),
                unstable=bool(intersects(x, [scale*t for t in wrong]))), dict(
                    time=runs, left=left, right=right, fault=fault)
