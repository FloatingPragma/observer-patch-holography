"""Two charges on opposite ports and one neutral address on the same twelve ports."""

from itertools import combinations
from math import cos, log, sqrt

import numpy as np
from scipy.linalg import block_diag

from ...dynamics import RATE
from .words import group

E = np.eye(12, dtype=int)


class Separation:
    def __init__(self, *, sign=1):
        if sign not in (-1, 1):
            raise ValueError("Choose a common reference sign")
        w = group()
        self.turns = np.array([E[:, w.ports[k]] for k in w.vertices])
        self.a = self.turns.sum(axis=0)
        self.adj = self.a//2-E
        self.opposite = (self.adj @ self.adj+E).argmin(axis=1)
        self.axes = [i for i in range(12) if i < self.opposite[i]]
        self.h = []
        self.line = []
        self.gaps = []
        for j in self.axes:
            rotation = self.turns[j]
            lock = sum(E-np.linalg.matrix_power(rotation, k) for k in range(1, 5))
            h = RATE*(12*E+sign*self.a+lock)
            d, v = np.linalg.eigh(h)
            if d[1]-d[0] < 1e-10:
                raise ValueError("The pair has no distinguished neutral line")
            self.gaps.append((d[0], d[1]-d[0]))
            self.line.append(v[:, 0]*np.sign(v[j, 0]))
            self.h.append(h)
        self.line = np.array(self.line)
        self.routes = {}
        self.connection = np.zeros((6, 6), int)
        self.travel = np.zeros((72, 72))
        for i, j in combinations(range(6), 2):
            x, y = self.axes[i], self.axes[j]
            stop = y if self.adj[x, y] else self.opposite[y]
            self.connection[i, j] = self.connection[j, i] = 1 if y == stop else -1
            choices = [p for p in self.turns if p[stop, x]]
            if len(choices) != 2:
                raise ValueError("The shortest step should have two vertex bookings")
            v = choices[0]
            self.routes[j, i], self.routes[i, j] = v, v.T
            lhs, rhs = slice(12*j, 12*j+12), slice(12*i, 12*i+12)
            self.travel[lhs, rhs], self.travel[rhs, lhs] = v, v.T
        self.lift = block_diag(*(v[:, None] for v in self.line))
        self.generator = block_diag(*self.h)+RATE*(5*np.eye(72)-self.travel)

    def loops(self):
        results = []
        for i, j, k in combinations(range(6), 3):
            word = self.routes[i, k] @ self.routes[k, j] @ self.routes[j, i]
            final = int(np.argmax(word[:, self.axes[i]]))
            if final not in (self.axes[i], self.opposite[self.axes[i]]):
                raise ValueError("The pair did not close")
            exchanged = final == self.opposite[self.axes[i]]
            visibility = self.line[i] @ word @ self.line[i]
            local = np.kron(self.line[i], self.line[i][self.opposite])
            moved = np.kron(word @ self.line[i], word @ self.line[i][self.opposite])
            if exchanged:
                moved = moved.reshape(12, 12).T.ravel()
            # Without a controlled turn, retain only the new axis at each stop.
            projected = np.prod([self.line[b] @ self.line[a]
                                 for a, b in ((i, j), (j, k), (k, i))])
            results.append(dict(path=(i, j, k, i), exchanged=bool(exchanged),
                                contrast=float(visibility), separate=float(local @ moved),
                                projected=float(projected)))
        return results

    def separation_cost(self):
        """Check what setting the neutral lock costs on a free individual mode."""
        rest = self.h[0]
        shifted = self.h[1]
        phi = self.line[0]
        base = phi @ rest @ phi
        # Sudden reorientation with the original neutral preparation retained.
        sudden = phi @ shifted @ phi
        booked = self.routes[1, 0] @ phi
        carried = booked @ shifted @ booked
        return dict(extra=float(base), sudden=float(sudden-base), carried=float(carried-base))

    def rates(self, stops, *, frozen=False):
        h = self.generator
        if frozen:
            # Move the charges without carrying their shared neutral comparison.
            bare = np.kron(np.ones((6, 6))-np.eye(6), E)
            h = h+RATE*(self.travel-bare)
        values, columns = np.linalg.eigh(h)
        incoming = columns.T @ self.lift[:, 0]
        outgoing = columns @ (np.exp(-1j*np.outer(values, stops))*incoming[:, None])
        return (abs(outgoing.reshape(6, 12, -1))**2).sum(axis=1).T


def predict(stops, sign=1):
    if sign == 1:
        return np.cos(sqrt(5)*RATE*np.array(stops))**2
    return np.array([(26+10*cos(6*RATE*t))/36 for t in stops])


def sample(trials=100_000, seed=563, risk=.01):
    if not isinstance(trials, int) or trials < 1 or not 0 < risk < 1:
        raise ValueError("Invalid trial plan")
    rng = np.random.default_rng(seed)
    stops = [1, 2, 3, 4]
    report = {}
    for sign, name in ((1, "charged"), (-1, "reversed")):
        s = Separation(sign=sign)
        prediction = predict(stops, sign)
        rates = s.rates(stops)
        if np.max(abs(rates.sum(axis=1)-1)) > 1e-10:
            raise ValueError("The pair leaves the six axes")
        hits = [rng.multinomial(trials, p/p.sum()).tolist() for p in rates]
        report[name] = dict(predicted=prediction.tolist(), rates=rates.tolist(),
                            frozen=s.rates(stops, frozen=True).tolist(), hits=hits,
                            loops=s.loops(), cost=s.separation_cost(), gap=s.gaps[0][1])
    bound = sqrt(log(4*len(stops)/risk)/(2*trials))+1e-10
    return dict(trials=trials, seed=seed, risk=risk, stops=stops, error=bound, **report)
