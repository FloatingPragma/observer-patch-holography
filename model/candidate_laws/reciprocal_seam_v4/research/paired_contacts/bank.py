"""One occupied reference for the two pairs, one parked slot and local copies."""

from itertools import product
from math import asin, atan2, hypot, pi, sqrt

import numpy as np
from scipy.sparse.linalg import expm_multiply

from ..charged_ring import spin
from ..internal_charge.balance import clock
from ..internal_charge.contacts import REST, SIDE, SITES, port, shift
from ..internal_charge.occupied import band
from .release import detector


def settings(s):
    """Use only the two sharp field bills and arrival on a neutral link."""
    g = asin(sqrt(clock()[1][0]))
    h = (s.fields[0]-s.fields[1])/2
    w = hypot(h, g)
    return atan2(g, h)/2, (w-g, w+g), g


class Bank:
    def __init__(self, s):
        self.s = s
        angle, lines, g = settings(s)
        if lines[0] <= 0:
            raise ValueError("No isolated light doublet")
        columns = []
        packets = np.zeros((s.h.shape[0], 2), complex)
        for q in product(2*pi*np.arange(SIDE)/SIDE, repeat=3):
            for heavy, d in enumerate(lines):
                w = detector(s, q, angle, heavy)
                h = band(np.array(q)*(-1 if heavy else 1), d, g)
                freq = np.linalg.norm(h[:, 0])
                # At zero the lower inputs are just the last two ports.
                low = (np.eye(4)-h/freq)[:, 2:]
                columns.append(w @ (low/np.linalg.norm(low, axis=0)))
                if not heavy:
                    high = (np.eye(4)+h/freq)[:, :2]
                    packets += w @ (high/np.linalg.norm(high, axis=0))/sqrt(SITES)
        self.packets = packets
        self.filled = np.column_stack(columns)
        self.rest = detector(s, REST, angle)
        self.banks = dict(ref=self.filled, extra=np.column_stack([self.filled, self.rest[:, 0]]),
                          hole=self.filled[:, 1:])
        v = self.filled
        if np.linalg.norm(v.conj().T @ v-np.eye(v.shape[1])) > 1e-10:
            raise ValueError("The reference is not orthogonal")
        if np.linalg.norm(s.h @ v-v @ (v.conj().T @ (s.h @ v))) > 1e-9:
            raise ValueError("The calibrated inputs do not stay filled")

    def weigh(self, store):
        base = self.s.work(self.filled)
        out = {}
        for name, v in self.banks.items():
            w = self.s.work(v)
            change = v.shape[1]-self.filled.shape[1]
            hv = self.s.h @ v
            # The same spin code travels into or out of storage.
            raw = float(sum((w-base)[:-1])-change*self.s.stores[store])
            out[name] = dict(work=w.tolist(), count=v.shape[1], parked=1-change, raw=raw,
                             charge=change*self.s.q, width=float(np.linalg.norm(hv-v @ (v.conj().T @ hv))))
        return out

    def turns(self):
        if not self.s.full:
            raise ValueError("Use all ten routes to check the word")
        order = spin.compare_orders()
        result = {}
        for label, v in self.banks.items():
            w = np.einsum("ab,xbi->xai", order, v.reshape(-1, 10, v.shape[1]))
            result[label] = float(spin.overlap(v, w.reshape(v.shape)).real)
        return result

    def exchange(self, axis):
        perm = shift(axis)**(SIDE//2)

        def move(v):
            return np.stack([perm @ row for row in v.reshape(4, SITES, -1)]).reshape(v.shape)

        report = {}
        for j, name in enumerate(("aligned", "opposite")):
            v = np.column_stack([self.filled, self.packets[:, 0], move(self.packets)[:, j]])
            if np.linalg.norm(v.conj().T @ v-np.eye(v.shape[1])) > 1e-10:
                raise ValueError("Overlapping packets")
            report[name] = float(spin.overlap(v, move(v)).real)
        return report

    def spread(self):
        """Read the changes on both material labels, including the shared background."""
        launch = np.column_stack([self.filled, self.packets[:, 0]])
        out = []
        for u in expm_multiply(-1j*self.s.h, launch, start=0, stop=4, num=5):
            p = abs(u.reshape(2, 2, SITES, self.s.dim, -1))**2
            excess = p.sum(axis=(3, 4))-p[..., :-1].sum(axis=(3, 4))
            out.append(excess.tolist())
        return out
