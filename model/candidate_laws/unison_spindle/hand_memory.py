"""What does the next carrier report after a sharp charge reading?"""
from dataclasses import dataclass
import json

import numpy as np

from ..unison_loom import reader
from . import charged_flight as cf, clock, overlap_clock


ID = np.eye(5, dtype=complex)
RESET = reader.RESET
PLUS = np.array([RESET, RESET*[1, 1, 1, 1j, 1]])


def step(duration):
    low = duration[:, None, None]*clock.LOW
    free = np.tile(ID, (len(low), 1, 1))
    free[:, :3, :3] = clock.AXIS+np.exp(-1j*low)*(ID[:3, :3]-clock.AXIS)
    free[:, 3:, 3:] *= np.exp(-1j*low*clock.RHO)
    return free


@dataclass
class Panel:
    rows: np.ndarray
    path: np.ndarray
    previous: np.ndarray

    def pairs(self, charge=None):
        """End with the same charge on both sides of each measured leg."""
        r = self.rows
        carried = (r["hops"] > 0) & (r["opening"] == r["closing"])
        if charge is None:
            carried &= r["opening"] != 0
        else:
            carried &= r["opening"] == charge
        chosen, = np.where(carried & (self.previous >= 0) & carried[self.previous])
        return self.previous[chosen], chosen

    def effects(self):
        return (reader.adjoint(self.path) @ PLUS[self.rows["end"]%2, :, None])[..., 0]


def panel(key, rate='fixed'):
    """Transport all five columns from each first preparation or read."""
    info, tape, signs = cf.delivery(key)
    rows, _ = cf.traces(info, signs)
    rows = rows[rows["write"] <= cf.STOP]
    z = (tape["lo"]-tape["hi"])[:cf.STOP]
    mesh, mask, links, move, power = overlap_clock.prepare(info, z)
    if not np.array_equal(mask, signs[:cf.STOP] != 0):
        raise ValueError("unmatched triggers")
    left, right = mesh.pair.T
    duration = overlap_clock.periods(power)[rate]
    hand = np.tile(ID, (mesh.n, 1, 1))
    paths = []
    for t, active in enumerate(mask):
        turn = reader.pulses(clock.ports.H[mesh.port], z[t]/np.sqrt(12))
        hand = step(duration[t]) @ hand
        for edges in mesh.visits:
            i, j = left[edges], right[edges]
            hand[i] = turn[edges] @ hand[i]
            hand[j] = reader.adjoint(turn[edges]) @ hand[j]
            moving = edges[move[t, edges]]
            i, j = left[moving], right[moving]
            hand[i], hand[j] = (reader.adjoint(links[t, moving]) @ hand[j],
                                links[t, moving] @ hand[i])
        paths.append(hand[active])
        hand[active] = ID
    index = {(r["write"], r["end"]):i for i, r in enumerate(rows)}
    previous = np.array([index[r["write"]-r["age"], r["origin"]] if r["write"] > r["age"]
                         else -1 for r in rows])
    if not np.all(rows["closing"][previous[previous >= 0]] == rows["opening"][previous >= 0]):
        raise ValueError("different charge at restart")
    return Panel(rows, np.concatenate(paths), previous)


def observations(a, mark=None):
    """One row per ordered pair of consecutive readings of the same charge."""
    first, second = a.pairs(mark)
    e = a.effects()[second]
    parity = a.rows["end"][first]%2
    measured = PLUS[parity]
    p = abs(e.conj() @ RESET)**2
    q = abs((e.conj()*measured).sum(axis=1))**2
    return np.rec.fromarrays([p, q, a.rows["plus"][second], a.rows["plus"][first], parity],
                             names=["fresh", "repeat", "hit", "previous", "parity"])


def log_bet(p, u, hit):
    return np.where(hit, np.log(p/u), np.log((1-p)/(1-u)))


def log_repeat(d):
    # After minus, any state in the four-dimensional minus subspace is allowed.
    u = np.where(d["previous"], d["repeat"], np.minimum(1-d["repeat"], d["fresh"]))
    if not (np.all((0 < u) & (u < 1)) and np.all((0 < d["fresh"]) & (d["fresh"] < 1))):
        raise ValueError("singular bet")
    return float(log_bet(d["fresh"], u, d["hit"]).sum())


def price(p, q, fee):
    """Choose a bet using only settings and the previous plus. Check it by duality."""
    lo, hi = np.minimum(p, q), np.maximum(p, q)
    for _ in range(50):
        u = (lo+hi)/2
        derivative = 1-2*q-(1-2*u)*np.sqrt(q*(1-q)/(u*(1-u)))
        up = (p-u)/(u*(1-u)) > fee*derivative
        lo, hi = np.where(up, u, lo), np.where(up, hi, u)
    g = (p-u)/(u*(1-u))
    # Top eigenvalue of g E + fee P, where tr(E P)=q.
    top = .5*(g+fee+np.hypot(g+fee*(2*q-1), 2*fee*np.sqrt(q*(1-q))))
    return u, top-fee-g*u


def memory_bound(d):
    """Lower bound on mean loss of the previous plus ray at the next observation."""
    if not len(d) or not np.all(d["previous"]):
        raise ValueError("need a preceding plus")
    p, q = d["fresh"], d["repeat"]
    fees = 2.**np.arange(-2, 6)
    penalty = np.log(20*3*len(fees))
    bounds = []
    for fee in fees:
        u, cost = price(p, q, fee)
        lower = (log_bet(p, u, d["hit"])-cost).sum()-penalty
        bounds.append(lower/(fee*len(d)))
    return float(max(0., max(bounds)))


def scores(d):
    plus = d["previous"]
    odd = plus & (d["parity"] == 1)
    return dict(pairs=len(d), odd_plus=int(odd.sum()), even_plus=int((plus & ~odd).sum()),
                log_repeat=log_repeat(d), odd=log_repeat(d[odd]), even=log_repeat(d[plus & ~odd]),
                minus=log_repeat(d[~plus]), minimum_loss=memory_bound(d[odd]))


def report():
    trials = {key:panel(key) for key in cf.bookings() if key.startswith("L2")}
    return {str(mark):scores(np.concatenate([observations(t, mark) for t in trials.values()]))
            for mark in (-1, 1, None)}


if __name__ == "__main__":
    print(json.dumps(report(), indent=2, allow_nan=False))
