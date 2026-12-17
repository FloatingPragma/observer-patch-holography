"""One visitor on entry 1235. Calculate position and work from the native schedule."""

from dataclasses import dataclass

import numpy as np
from scipy.linalg import schur

from ..... import dynamics
from .....openwave.row_26 import first_charge as first

guide = first.pv.guide
neutral = first.n
UNIFORM = np.ones_like(neutral.ID)/20
CALENDAR = [[(4, 5), (3, 0)], [(5, 6), (2, 3)], [(3, 4), (1, 2)]]


@dataclass
class Visitor:
    stock: int
    sector: dynamics.Sector
    injection: np.ndarray
    labels: np.ndarray
    gates: list

    def positions(self, x):
        return np.stack([guide.effect(x, mask) for mask in self.labels.T])

    def evolve(self, count, initial):
        x = initial
        for t in range(count):
            x = guide.advance(self.gates[t % 3], x)
        return x

    def panel(self, last):
        x = self.injection
        for t in range(1, last+1):
            x = guide.advance(self.gates[(t-1) % 3], x)
            yield t, self.positions(x)

    def period(self, source):
        """Work just before each live matching. Include the switch back to the first."""
        s = self.sector
        field = []
        exchange = []
        states = [source]
        for gate, layer in zip(self.gates, s.layers, strict=True):
            x = states[-1]
            field.append(x.conj().T @ (s.electric[:, None]*x))
            delta = sum(x-x[s.swaps[k]] for k in layer)
            exchange.append(dynamics.RATE*x.conj().T @ delta)
            states.append(guide.advance(gate, x))
        work = np.array(field)+np.array(exchange)
        x = states[-1]
        delta = sum(x-x[s.swaps[k]] for k in s.layers[0])
        last = x.conj().T @ (s.electric[:, None]*x+dynamics.RATE*delta)
        switches = np.diff(np.concatenate((work, last[None, :, :])), axis=0)
        return x, dict(field=np.array(field), exchange=np.array(exchange), switches=switches)


def registered(sheet, parent, stock, priced=True):
    if stock not in (1, 5):
        raise ValueError("Compare the lower and the colour")
    s, calendar, x, labels = guide.open_guide(sheet, [parent], [stock])
    if len(s.layers) != 3 or len(s.words) != 140:
        raise ValueError("Check guide and calendar")
    return Visitor(stock, s, x, labels == stock, guide.gates(s, price=priced)), calendar


def launch(stock, priced=True):
    visitor, calendar = registered(guide.registration()["1235"], 3, stock, priced)
    if calendar != CALENDAR:
        raise ValueError("Check the entry 1235 calendar")
    return visitor


def early(visitor):
    checks = {}
    for t, effects in visitor.panel(18):
        if t in first.SETTINGS:
            weights = first.SETTINGS[t][0]
            _, c, extrema = first.calibration(effects, weights, -100., 100.)
            checks[t] = dict(reference=c, ratios=extrema)
    return checks


def decompose(visitor):
    """Propose every stationary ray. An independent interval check tests all of them."""
    u, work = visitor.period(np.eye(len(visitor.sector.words), dtype=complex))
    t, vectors = schur(u, output="complex")
    phases = t.diagonal()
    np.testing.assert_allclose(u @ vectors, vectors*phases, rtol=0, atol=1e-12)
    h = (work["field"]+work["exchange"]).mean(axis=0)
    values = np.sum(vectors.conj()*(h @ vectors), axis=0).real
    order = values.argsort()
    return phases[order], vectors[:, order], values[order]


def lowest(visitor):
    phases, vectors, values = decompose(visitor)
    v = vectors[:, :1]
    end, work = visitor.period(v)
    np.testing.assert_allclose(v*phases[0], end, rtol=0, atol=1e-12)
    cost = {k: a[:, 0, 0].real for k, a in work.items()}
    uniform = visitor.labels/np.sqrt(20)
    np.testing.assert_allclose(uniform @ (uniform.T @ v), v, rtol=0, atol=1e-12)
    score = v.conj().T @ visitor.injection
    effect = score.conj().T @ score
    gain = float(np.trace(effect).real)
    np.testing.assert_allclose(effect, gain*UNIFORM, rtol=0, atol=1e-12)
    # A closed period restores every occupation, including the electric readings.
    electric = visitor.sector.electric
    updates = []
    x = v
    for gate in visitor.gates:
        before = abs(x[:, 0])**2
        y = guide.advance(gate, x)
        after = abs(y[:, 0])**2
        updates.append([float((after-before) @ electric), float(np.max(abs(
            visitor.labels.T @ (after-before))))])
        x = y
    separation = abs(phases[:, None]-phases[None, :])+np.eye(len(phases))
    return dict(mean=values[0], second=values[1], phase=-np.angle(phases[0])/3,
                separation=separation.min(), launch_gain=gain, steps=cost, changes=updates,
                position=visitor.positions(v)[:, 0, 0].real)


def held(visitor):
    # A fresh comparison. Earlier position measurements would change this operator.
    start = visitor.evolve(150, visitor.injection)
    finish, work = visitor.period(start)
    field = work["field"].mean(axis=0)
    exchange = work["exchange"].mean(axis=0)
    return dict(home=visitor.positions(finish)[-1], field=field, exchange=exchange,
                total=field+exchange, controller=work["switches"].sum(axis=0))
