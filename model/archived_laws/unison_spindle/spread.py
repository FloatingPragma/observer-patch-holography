"""Compare the rise after identical compensated decisions at different dates."""
import json
from typing import NamedTuple

import numpy as np
from scipy.sparse.csgraph import shortest_path
from scipy.stats import chi2

from ..chime import ports, sphere
from ..unison.round_screen import geometry
from ..unison_loom import balance, carrier, later, reader
from . import round_trip
from .clock import HERE

END = 56
LAGS = 40


class Panel(NamedTuple):
    launch: np.ndarray
    k: np.ndarray
    lag: np.ndarray
    steps: np.ndarray
    arc: np.ndarray
    chord: np.ndarray
    meter: np.ndarray
    axis: np.ndarray
    y: np.ndarray
    guide: np.ndarray
    side: np.ndarray
    cross: np.ndarray


def dot(x, y):
    return (x*y).sum(-1)


def unit(x):
    return x/np.linalg.norm(x, axis=-1, keepdims=True)


def axes(actual, other, bit):
    """Read the signed unit component orthogonal to the common signal."""
    common = unit(actual+other)
    d = (actual-other)/2
    d = d-dot(d, common)[..., None]*common
    a = common[..., [1, 0, 3, 2]]*[-1, 1, -1, 1]
    b = common[..., [2, 3, 0, 1]]*[-1, 1, 1, -1]
    weak = np.linalg.norm(d, axis=-1) < 1.e-4
    d[weak] = (2*bit-1)*a[weak]
    main = unit(d)
    # A second, transverse meter, with zero ideal mean outside the fallback.
    trial = np.where((abs(dot(main, a)) < .8)[..., None], a, b)
    side = unit(trial-dot(trial, main)[..., None]*main)
    return main, side


def advance(m, link, field, gain):
    stats, grad = reader.loops_and_gradient(m, link)
    field = field + (gain[:, None, None]*reader.Y-reader.H*grad)
    return stats, link @ reader.drift(field), field


def forecasts(info, contrast):
    """Compute both analysers from settings and transactions, without detector answers."""
    m = reader.layout(info)
    code = sphere._codes(info).reshape(m.n, -1, 3)[m.pair[:, 0], :, m.slot[:, 0]].T.astype(int)
    gains = (code//3 % 3-code//27)[:END]
    _, marked = later.verified(info, dict(lo=contrast, hi=0.))
    z = contrast[0]/np.sqrt(12)
    link = reader.pulses(ports.H[m.port], z)
    field = np.zeros_like(link)
    start, pred = [], []
    for gain in gains:
        start.append((link, field))
        report, link, field = advance(m, link, field, gain)
        pred.append(report)
    pred = np.array(pred)
    for index, edge, bit in marked:
        k = index+1
        if k+20 > len(gains):
            continue
        stop = min(k+LAGS, len(gains))
        flux = gains[index:stop].copy()
        flux[:2, edge] += (1-2*bit)*np.array([1, -1])
        link, field = start[index]
        out = []
        for gain in flux:
            report, link, field = advance(m, link, field, gain)
            out.append(report)
        yield k, edge, bit, pred[k:stop], np.array(out[1:])


def history(key, receipts):
    info, tape, _ = round_trip.receive(key, receipts)
    xyz = geometry.chart(np.asarray(info['faces'])).xyz
    events, p = measurements(info, tape, xyz)
    return events, p, directions(info, events, p)


def measurements(info, tape, xyz):
    """Project recorded loop readings using the caller's unit directions."""
    C = abs(balance.loops(info, balance.design(info)[0])).astype(int)
    path = shortest_path(C.T@C > 0, directed=False, unweighted=True).astype(int)
    rows, events = [], []
    for k, e, bit, p, q in forecasts(info, tape['lo']-tape['hi']):
        ends = np.flatnonzero(C[e])
        depth = path[ends].min(0)
        angle = np.arccos(np.clip(xyz[ends]@xyz.T, -1., 1.)).min(0)
        t, j = np.where((np.arange(len(p))[:, None] >= depth) & (depth > 0))
        main, side = axes(p[t, j], q[t, j], bit)
        y = tape['rate'][k+t, j]
        meter = (k+t)*len(xyz)+j
        rows.append(Panel(np.full_like(t, len(rows)), np.full_like(t, k), t,
                          depth[j], angle[j].round(10),
                          (2*np.sin(angle[j]/2)).round(10), meter, main,
                          dot(y, main), dot(p[t, j], main), dot(y, side), side))
        events.append([int(k), int(e), int(bit)])
    if not rows:
        return events, None
    return events, Panel(*(np.concatenate(col) for col in zip(*rows)))


def combine(panels):
    return Panel(*(np.concatenate(col) for col in zip(*[
        p._replace(meter=p.meter+100000*i) for i, p in enumerate(panels)
    ])))


def uncertainty(p, weights):
    """Add coefficients on each original quadrature before taking the norm."""
    return float(np.sqrt(3*sum(np.sum(np.bincount(p.meter, weights*u)**2) for u in p.axis.T)))


def contrast(p, w):
    se = uncertainty(p, w)
    return dict(reading=float(w@p.y), se=se, guide=float(w@p.guide))


def rank_bound(terms, y, meter, axes):
    """Any fixed unit null vector leaves a three-component noise vector."""
    covariance = np.zeros((9, 9))
    for axis in axes.T:
        weights = np.array([np.bincount(meter, w*axis) for w in terms.T])
        covariance += 3*weights@weights.T
    largest = np.linalg.eigvalsh(covariance)[-1]
    matrix = (y@terms).reshape(3, 3)
    sv = np.linalg.svd(matrix, compute_uv=False)
    return dict(matrix=matrix.tolist(), singular=sv.tolist(), sd=float(np.sqrt(largest)),
                tail=float(chi2.sf(sv[-1]**2/largest, 3)))


def directions(info, events, p):
    """Use the lowest nonconstant cluster on the delivered wiring."""
    C, _ = carrier.oriented(info)
    V = unit(carrier.spatial(C)[0])
    endpoints = abs(C)[np.array(events)[:, 1]]@V
    use = (16 <= p.lag) & (p.lag < 36)
    launch, meter = p.launch[use], p.meter[use]
    source = unit(endpoints)[launch]
    # At these lags every launch sees every corner except its two endpoints.
    receiver = V[meter % len(V)]-((V.sum(0)-endpoints)/(len(V)-2))[launch]
    eig, basis = np.linalg.eigh(source.T@source/len(source))
    whiten = (basis/np.sqrt(eig))@basis.T
    terms = ((source@whiten)[:, :, None]*receiver[:, None, :]).reshape(-1, 9)/len(source)
    return dict(rows=len(terms), meters=len(np.unique(meter)),
                main=rank_bound(terms, p.y[use], meter, p.axis[use]),
                side=rank_bound(terms, p.side[use], meter, p.cross[use]))


def collect():
    book = json.loads((HERE/'manifest.json').read_bytes())
    return {k: history(k, row['receipts']) for k, row in book.items() if k.startswith('L2')}


def summary(entries):
    result = {}
    for key, (events, p, rank) in entries.items():
        result[key] = dict(launches=events, count=len(events), rows=len(p.y),
                           meters=len(np.unique(p.meter)), rank=rank)
    return result
