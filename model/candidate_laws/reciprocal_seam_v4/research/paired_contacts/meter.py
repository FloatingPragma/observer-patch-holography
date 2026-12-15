"""Couple a parked pair to one patch and retain all off-resonance returns."""

from math import sqrt

import numpy as np
from scipy.linalg import eigh

from ..contact_order.meter import neutral
from ..internal_charge.balance import supply
from ..internal_charge.contacts import SITES
from .release import EVEN, ODD, RATE


def reduce(s, spot):
    """Retain the projection of the site in every eigenspace. Check closure."""
    values, v = eigh(s.h.toarray())
    ids = np.split(np.arange(len(values)), np.flatnonzero(np.diff(values) > 1e-9)+1)
    columns = []
    for group in ids:
        a = v[:, group]
        z = a @ (a.conj().T @ spot)
        scale = np.linalg.norm(z)
        if scale > 1e-10:
            columns.append(z/scale)
    w = np.column_stack(columns)
    residual = s.h @ w-w @ (w.conj().T @ (s.h @ w))
    if (np.linalg.norm(residual) > 1e-10
            or np.linalg.norm(spot-w @ (w.conj().T @ spot)) > 1e-10):
        raise ValueError("The reduced guide omits an active mode")
    return w


class Contact:
    def __init__(self, bank, *, hole=False, site=0):
        s = bank.s
        if s.full or not 0 <= site < SITES:
            raise ValueError("Use the selected spin pair at one patch")
        self.s = s
        self.hole = hole
        self.coarse = 4*supply(0)[0]/3
        # The splitter uses sharp exchange signs, without a charged mixing angle.
        path = np.kron(EVEN, ODD) if hole else np.kron(ODD, EVEN)
        self.spot = np.kron(path, np.eye(SITES*2)[:, 2*site])
        w = reduce(s, self.spot)
        self.w = w
        self.h = w.conj().T @ (s.h @ w)
        self.x = w.conj().T @ self.spot
        e = np.repeat(s.fields, 4*SITES)
        self.electric = w.conj().T @ (e[:, None]*w)
        self.rest = bank.rest[:, 2 if hole else 0]
        self.remaining = bank.banks["hole" if hole else "ref"]
        a = self.remaining.conj().T @ w
        p = a.conj().T @ a
        if np.linalg.norm(p @ p-p) > 1e-10:
            raise ValueError("The omitted guide is entangled with the supplied occupancy")
        values, u = eigh(p)
        self.common = u[:, values > .5]
        self.edge = w.conj().T @ self.rest
        if abs(np.linalg.norm(self.edge)-1) > 1e-10:
            raise ValueError("The target spin lies outside the active span")

    def transfer(self, store, tick, *, reverse=False, full=False, duration=4096):
        if store not in (0, 1):
            raise ValueError("Choose one storage position")
        dial = neutral(tick)
        signed = dial if store else -dial
        park = self.s.stores[store]
        if full:
            x, guide = self.spot, self.s.h.toarray()
            common, rest = self.remaining, self.rest
            field = np.diag(np.repeat(self.s.fields, 4*SITES))
        else:
            x, guide = self.x, self.h
            common, rest, field = self.common, self.edge, self.electric
        occupied = np.pad(common, ((0, 1), (0, 0)))
        kind = np.eye(len(x)+1)[:, -1]
        stored = np.column_stack([occupied, kind])
        filled = np.column_stack([occupied, np.r_[rest, 0.]])
        before, target = (filled, stored) if self.hole != reverse else (stored, filled)
        h = np.pad(guide, ((0, 1), (0, 1)))
        h[-1, -1] = park+self.coarse+signed
        h[:-1, -1], h[-1, :-1] = RATE*x/256, RATE*x.conj()/256
        d, v = eigh(h)
        out = (v*np.exp(-1j*duration*d)) @ (v.conj().T @ before)
        success = abs(np.linalg.det(target.conj().T @ out))**2
        diff = out @ out.conj().T-before @ before.conj().T
        delta = float(diff[-1, -1].real)
        de = np.trace(field @ diff[:-1, :-1]).real
        dh = np.trace(guide @ diff[:-1, :-1]).real
        switch = -2*RATE*np.vdot(x, diff[:-1, -1]).real/256
        costs = dict(field=float(de), contacts=float(dh-de), store=float(park*delta),
                     coarse=float(self.coarse*delta), dial=float(signed*delta))
        u = occupied.conj().T @ out
        r = rest.conj() @ out[:-1]
        joint = np.vstack([u, r, out[-1]])
        vacancy = 1-np.linalg.det(u @ u.conj().T).real
        outside = 1-np.linalg.det(joint.conj().T @ joint).real
        z = np.vdot(r, r).real
        signs = [np.linalg.norm(x.conj() @ out[:-1]+i*out[-1])**2/2 for i in (1, -1)]
        flags = [dial/(4*RATE), abs(delta), 1-z if self.hole != reverse else z,
                 *signs, vacancy, outside]
        return dict(store=store, hole=self.hole, tick=tick, success=float(success),
                    work=costs, switch=float(switch), flags=list(map(float, flags)),
                    residual=float(sum(costs.values())-switch))

    def scan(self, store, trials, rng):
        """Only counted whole-bank returns choose which settings to expose next."""
        def count(rows):
            return [int(rng.binomial(trials, a["success"])) for a in rows]

        grid = [self.transfer(store, j) for j in range(49)]
        hits = count(grid)
        best = int(np.argmax(hits))
        fine = [self.transfer(store, best+j/16) for j in range(-15, 16)
                if j and best*16+j >= 0]
        grid.extend(fine)
        hits.extend(count(fine))
        peak = grid[int(np.argmax(hits))]
        return dict(grid=grid, returns=hits, peak=peak,
                    reverse=self.transfer(store, peak["tick"], reverse=True))
