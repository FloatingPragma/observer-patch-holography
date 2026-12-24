"""Time the feedback of a field launch using the sender's own analogue reports."""
import json
from typing import NamedTuple

import numpy as np

from ..chime import ports, sphere
from ..unison_loom import connection, reader
from . import charged_flight as cf, clock, launch


class Station(NamedTuple):
    home: int
    edges: np.ndarray
    corners: np.ndarray
    depth: np.ndarray
    reach: np.ndarray


def station(info, mesh, choice):
    """The first shared home on the three-edge launch path."""
    a, b = mesh.pair[choice["edges"][:2]]
    home, = set(a).intersection(b)
    corners = np.asarray(info["faces"][home])
    _, depth, _ = launch.depth(mesh, choice)
    if np.any(depth[corners] != 0):
        raise ValueError("the sender must see three launch corners")
    # Keep relays at the same distance from this home and the full support.
    reach = np.full(mesh.corners, mesh.corners)
    reach[corners] = 0
    for _ in range(mesh.corners):
        old = reach.copy()
        for face in info["faces"]:
            reach[face] = np.minimum(reach[face], 1+min(reach[face]))
        if np.array_equal(old, reach):
            break
    if reach.max() >= mesh.corners or np.any(reach < depth):
        raise ValueError("inconsistent incidence")
    return Station(int(home), choice["edges"][:2], corners, depth, reach)


def inputs(info, opening, choice):
    """Keep both legal launch solutions. No analogue answer is a setting."""
    mesh = reader.layout(info)
    stop = min(info["passes"], clock.STOP)
    code = sphere._codes(info).reshape(mesh.n, -1, 3)[
        mesh.pair[:, 0], :stop, mesh.slot[:, 0]].astype(int).T
    flux = code//3 % 3-code//27
    branch = launch.identify(choice, opening)
    phases = np.tile(opening/np.sqrt(12), (2, 1))
    phases[:, choice["edges"]] = choice["alternatives"]
    # Preserve the exact recorded angles for the nominal prediction.
    phases[branch] = opening/np.sqrt(12)
    start = np.stack([reader.pulses(ports.H[mesh.port], x) for x in phases])
    return mesh, flux, start, branch


def local(s, rate, field):
    return np.r_[rate[s.corners].ravel(), connection.central(field[s.edges])]


def forward(m, flux, u, s, last):
    """Return local means and the short prefix needed at the relay."""
    e = np.zeros_like(u)
    means, prefix = [], []
    for t, row in enumerate(flux):
        rate, force = reader.loops_and_gradient(m, u)
        e = e+row[:, None, None]*reader.Y-reader.H*force
        if t <= last:
            prefix.append((u, e, rate))
        means.append(local(s, rate, e))
        u = u @ reader.drift(e)
    return np.stack(means), prefix


def response(m, s, depth, rate):
    """The central circulation from the first reports at the selected corners."""
    use = (s.depth == depth) & (s.reach == depth)
    z = (2*rate[:, 1]-3*rate[:, 3])/5
    current = np.zeros(len(m.pair))
    for c, ids, backward in m.rings:
        gain = (6/ids.shape[1])*np.where(use[c], z[c], 0.)
        np.add.at(current, ids, np.where(backward, -1, 1)*gain[:, None])
    return -reader.H*current


def perturb(m, flux, s, prefix, d, change, delay):
    """Retard or omit just the first branch-sensitive kick, then evolve freely."""
    u, e, rate = prefix[d]
    e = e+change
    local_means = [local(s, rate, e)]
    for k in range(d+1, len(flux)):
        u = u @ reader.drift(e)
        rate, force = reader.loops_and_gradient(m, u)
        e = e+flux[k, :, None, None]*reader.Y-reader.H*force
        if delay and k == d+1:
            e -= change
        local_means.append(local(s, rate, e))
    return np.stack(local_means)


def predict(m, flux, s, prefix, other, depth, delay):
    """Keep the average of the two first impulses, removing half the difference."""
    first, second = [response(m, s, depth, p[depth][2]) for p in (prefix, other)]
    change = (second-first)[:, None, None]*reader.Y/2
    return perturb(m, flux, s, prefix, depth, change, delay)


def score(y, ref, control):
    """Independent, variance-three channels at one observer, one row per write."""
    diff = ref-control
    return dict(gain=float(np.sum(diff*(y-(ref+control)/2))/3),
                expected=float(np.sum(diff**2)/6), count=int(y.size))


def compare(s, tape, ref, control, d):
    delta = ref-control
    # Row zero here is write d+1. The source loops can respond at 2d+1.
    if abs(delta[:d]).max() > 1.e-9:
        raise ArithmeticError("return before the causal bound")
    start = d
    t = len(ref)+start
    y = tape["rate"][start:t, s.corners].reshape(len(ref), -1)
    c = tape["close"][start:t, s.edges]
    o = (tape["lo"][start+1:t, s.edges]+tape["hi"][start+1:t, s.edges])/2
    a, b = ref[:, 12:], control[:, 12:]
    loop = score(y, ref[:, :12], control[:, :12])
    close = score(c, a, b)
    opening = score(o, a[:-1], b[:-1])
    curve = (delta*(np.column_stack((y, c))-(ref+control)/2)).sum(axis=1)/3
    curve[1:] += ((a-b)[:-1]*(o-(a+b)[:-1]/2)).sum(axis=1)/3
    return dict(loops=loop, closing=close, opening=opening,
                gain=float(curve.sum()), early=float(curve[:24-start].sum()),
                first=float(curve[d]), expected_first=float((delta[d]**2).sum()/6),
                first_loop_gap=float(abs(delta[d, :12]).max()))


def records(key):
    """Use the same disjoint survey and primary launch as the remote detector."""
    info, tape, signs = cf.delivery(key)
    diff = (tape["lo"]-tape["hi"])[:clock.STOP]
    choice = max(launch.first(info, diff[0]), key=lambda v: v["score"])
    return info, tape, signs, diff, choice


def trial(key, depths=(1, 2, 3, 4)):
    info, tape, _, diff, choice = records(key)
    opening = diff[0]
    m, flux, start, branch = inputs(info, opening, choice)
    s = station(info, m, choice)
    ref, prefix = forward(m, flux, start[branch], s, max(depths))
    _, other = forward(m, flux[:max(depths)+1], start[1-branch], s, max(depths))
    out = {}
    for d in depths:
        if d < 1:
            raise ValueError("the response must be remote")
        if len(flux) <= 2*d:
            continue
        r = (s.depth == d) & (s.reach == d)
        if not r.any():
            continue
        wave = np.stack([a[2][r]-b[2][r] for a, b in zip(prefix, other, strict=True)])
        if abs(wave[:d]).max() > 1.e-9:
            raise ArithmeticError("relay sees an early signal")
        ctrl = {}
        for label, wait in (("delay", True), ("omit", False)):
            response = predict(m, flux, s, prefix, other, d, wait)
            ctrl[label] = compare(s, tape, ref[d:], response, d)
        out[d] = dict(relays=np.flatnonzero(r).tolist(), outward=float(np.sum(wave[d]**2)/6),
                      **ctrl)
    return dict(home=s.home, corner=choice["corner"], edges=s.edges.tolist(),
                corners=s.corners.tolist(), writes=len(flux), layers=out)


def report():
    histories = {key:trial(key) for key in cf.bookings()}
    pooled = {}
    for d in (1, 2, 3, 4):
        rows = [r["layers"][d] for r in histories.values() if d in r["layers"]]
        group = dict(histories=len(rows), relays=sum(len(r["relays"]) for r in rows),
                     outward=sum(r["outward"] for r in rows))
        for test in ("delay", "omit"):
            p = [r[test] for r in rows]
            scores = {k:sum(r[k] for r in p) for k in ("gain", "early", "first", "expected_first")}
            for k in ("loops", "closing", "opening"):
                scores[k] = {a:sum(r[k][a] for r in p) for a in ("gain", "expected", "count")}
            group[test] = scores
        pooled[d] = group
    return dict(histories=histories, pooled=pooled)


if __name__ == "__main__":
    print(json.dumps(report(), indent=2, allow_nan=False))
