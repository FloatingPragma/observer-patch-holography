"""One fixed-charge route code at every occupied address, including either store."""

import numpy as np

from . import frames, orders
from .release import EYE, GRAD, RATE, wave


def lift(x, v):
    return np.kron(x, v)


def pack(columns):
    return np.column_stack(columns)


def energy(sign=1):
    """Twelve nonnegative comparisons against the negative or positive reference."""
    if sign not in (-1, 1):
        raise ValueError("Use one common reference sign")
    turns = sum(frames.vertex(j) for j in range(12))
    return RATE*(12*np.eye(10)+sign*(turns+turns.conj().T)/2)


def overlap(u, v):
    """For normalized alternating products the common-arm amplitude is a determinant."""
    return np.linalg.det(u.conj().T @ v)


class Cell:
    def __init__(self, ring, upper, sign=1):
        self.ring = ring
        self.upper = upper
        self.sign = sign
        self.h = np.kron(ring.h, np.eye(10)) + np.kron(EYE, energy(sign))
        self.low = wave(1-upper)
        self.high = wave(upper)
        self.code, _ = frames.code()
        self.a, self.b = self.code.T
        self.moving = [lift(x, v) for x in ring.spectators(upper) for v in (self.a, self.b)]
        self.core = self.moving + [lift(self.low, self.a), lift(self.low, self.b)]
        self.stores = [lift(EYE[i], self.a) for i in (12, 13)]

    def preparations(self, store=12):
        """Keep fourteen lowers. Leave the external reference route untouched by turns."""
        if store not in (12, 13):
            raise ValueError("Choose a store")
        return dict(ref=pack(self.core+self.stores),
                    extra=pack(self.core+[lift(self.high, self.a), self.stores[13-store]]),
                    hole=pack(self.moving+[lift(self.low, self.a), *self.stores,
                                           lift(EYE[25-store], self.b)]))

    def measure(self, v):
        """Price the full code by measured fields, exchange signs and booked returns."""
        by_place = v.reshape(14, 10, -1)
        loads = (abs(by_place)**2).sum(axis=(1, 2))
        field = float((loads @ self.ring.electric).sum())
        link = np.linalg.norm(GRAD @ by_place.reshape(14, -1))**2*self.ring.gain
        by_route = by_place.transpose(1, 0, 2).reshape(10, -1)
        frame = sum(RATE*np.linalg.norm(by_route+self.sign*frames.vertex(j) @ by_route)**2/2
                    for j in range(12))
        return np.array([field, link, frame]), loads

    def scale(self, store=12):
        inputs = self.preparations(store)
        audits = {}
        for label, v in inputs.items():
            prices, load = self.measure(v)
            hv = self.h @ v
            width = np.linalg.norm(hv-v @ (v.conj().T @ hv))
            audits[label] = dict(prices=prices.tolist(), width=float(width),
                                 rim=float(load[:12].sum()), parked=load[12:].tolist())
        raw = np.array([audits[k]["prices"] for k in ("extra", "hole")])-audits["ref"]["prices"]
        base = np.mean([self.measure(lift(x, self.a)[:, None])[0] for x in EYE[:12]], axis=0)
        a, b = [self.measure(lift(EYE[i], self.a)[:, None])[0] for i in (store, 25-store)]
        offset = np.array([base-a, b-base])
        return dict(banks=audits, raw=raw.sum(axis=1).tolist(), zero=offset.sum(axis=1).tolist(),
                    relative=(raw-offset).sum(axis=1).tolist())

    @staticmethod
    def rotate(v, u):
        """Only the ring holders turn their local cells."""
        y = v.copy()
        y[:120] = np.einsum("ab,xbi->xai", u, v[:120].reshape(12, 10, -1)).reshape(120, -1)
        return y

    def compare(self, u):
        return {key: float(overlap(v, self.rotate(v, u)).real)
                for key, v in self.preparations().items()}

    def exchange(self):
        """Two upper packets over the complete twelve-input reference."""
        a, b = orders.packets(self.ring, self.upper)
        out = {}
        for name, second in (("aligned", self.a), ("opposite", self.b)):
            v = pack(self.core+[lift(a, self.a), lift(b, second)])
            moved = np.kron(orders.translate(6), np.eye(10)) @ v
            out[name] = float(overlap(v, moved).real)
        return out


def half_turns():
    """Compare two half turns about orthogonal chart axes with their reversed word."""
    from ... import charts

    return tuple(tuple(frames.turn(p, u) for p, _, u in charts.lifts() if tuple(p) == axis)
                 for axis in frames.frames()[0])


def compare_orders():
    x, y, _ = half_turns()
    a, b = x[0], y[0]
    return (a @ b).conj().T @ (b @ a)


def twist(sign):
    """Scalar seam control on the twelve holders, in the same charge sector."""
    if sign not in (1, -1):
        raise ValueError("Use a signed closure")
    t = np.roll(np.eye(12), 1, axis=0)
    t[0, -1] = sign
    reflection = np.eye(12)[:, (-np.arange(12)) % 12]
    reflection[1:] *= sign
    return t, reflection
