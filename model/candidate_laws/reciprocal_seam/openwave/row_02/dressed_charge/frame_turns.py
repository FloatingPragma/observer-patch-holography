"""An induced turn on 30 charged positions with the actual fixed-charge charts."""

from dataclasses import dataclass
from functools import cache
import json
from math import log, sqrt

import numpy as np

from model.executable_model.carrier import CELL_SEAMS
from . import identity

ROOT5 = sqrt(5)
SPECTRUM = (-(1+ROOT5)/4, -1/4, 1/6, (ROOT5-1)/4)


@dataclass(frozen=True)
class Group:
    bearings: np.ndarray
    prod: np.ndarray
    dest: np.ndarray
    turns: np.ndarray
    section: np.ndarray

    def residual(self, section):
        inverse = self.prod.argmin(axis=1)
        if not np.all(self.dest[section, self.origin] == np.arange(30)):
            raise ValueError("Frames fail to point along the selected bearings")
        h = self.prod[inverse[section[self.dest]], self.prod[:, section]]
        # 112 is the iZ chart. Central minus is two such turns.
        powers = np.full(120, -1)
        powers[[0, 112, 1, 113]] = np.arange(4)
        if np.any(powers[h] < 0):
            raise ValueError("Residual outside the charge stabilizer")
        return powers[h]

    @property
    def origin(self):
        return int(self.bearings[:, 2].argmax())

    @property
    def power(self):
        return self.residual(self.section)


@cache
def group():
    slots = np.array(identity.operator_state_tables()[0])
    # Even detector slots give one lift per map. Retain its opposite sign
    # as a group element, distinct from the odd detector slot (inverse).
    rot = slots[::2, :3, :3].real
    weak = slots[::2, 3:, 3:]
    signed = np.stack((weak, -weak), axis=1).reshape(120, 2, 2)
    products = signed[:, None] @ signed[None, :]
    overlap = (products.reshape(120, 120, 4) @ signed.reshape(120, 4).conj().T).real
    prod = overlap.argmax(axis=2)
    np.testing.assert_allclose(signed[prod], products, atol=1e-12, rtol=0)
    np.testing.assert_allclose(signed[112], np.diag([1j, -1j]), atol=1e-12)
    np.testing.assert_allclose(slots[113, 3:, 3:], signed[113], atol=1e-12)
    np.testing.assert_array_equal(np.sort(prod, axis=1), np.tile(np.arange(120), (120, 1)))

    v = np.array(identity.oriented_cell_frames()[0].evalf(), float).T
    bearings = np.array([v[i]+v[j] for i, j in sorted(CELL_SEAMS)])
    bearings /= np.linalg.norm(bearings, axis=1)[:, None]
    images = (rot @ bearings.T).transpose(0, 2, 1)
    dest = np.repeat((images @ bearings.T).argmax(axis=2), 2, axis=0)
    np.testing.assert_allclose(bearings[dest[::2]], images, atol=1e-12)
    np.testing.assert_array_equal(dest[prod], dest[:, dest])
    turns = np.flatnonzero(abs(np.trace(signed, axis1=1, axis2=2).real-(ROOT5-1)/2) < 1e-10)
    if len(turns) != 12:
        raise ValueError("Missing order-five vertex turns")
    origin = bearings[:, 2].argmax()
    section = np.array([np.flatnonzero(dest[:, origin] == k)[0] for k in range(30)])
    bare = Group(bearings, prod, dest, turns, section)
    power = bare.power
    np.testing.assert_array_equal(power[prod], (power[:, dest]+power[None, :, :]) % 4)
    for x in (bearings, prod, dest, turns, section):
        x.flags.writeable = False
    return bare


def matrices(character=-1j, section=None):
    """Charge-preserving monomial operators on the occupied slots."""
    g = group()
    power = g.power if section is None else g.residual(section)
    return (np.eye(30)[g.dest]*(character**power)[:, :, None]).transpose(0, 2, 1)


def selector(ops):
    """Coherent mean of 12 registered turns, with holds or a central turn."""
    mean = ops[group().turns].mean(axis=0)
    out = np.eye(30, dtype=complex)
    for b in SPECTRUM[1:]:
        control = ops[1 if b > 0 else 0]
        out = (mean+abs(b)*control) @ out / (1+abs(b))
    return out


def projector():
    return selector(matrices()) * (-7/ROOT5)


def counter(probabilities, success):
    """Two independent conditional charge frequencies, including failed selections."""
    rng = np.random.default_rng(50170416)
    copies = 2**24
    failed = rng.negative_binomial(copies, success, 2)
    hits = rng.binomial(copies, probabilities)
    x, y = hits/copies
    e = sqrt(log(4/.01)/(2*copies))
    if x <= e:
        raise ArithmeticError("Unresolved charge ratio")
    return dict(accepted=copies, failed=failed.tolist(), opposite=hits.tolist(),
                ratio=[(y-e)/(x+e), (y+e)/(x-e)])


def readout():
    g = group()
    ops = matrices()
    average = ops[g.turns].mean(axis=0)
    p = projector()
    np.testing.assert_allclose(p @ p, p, atol=1e-12)
    np.testing.assert_allclose(p.conj().T, p, atol=1e-12)
    np.testing.assert_allclose(np.linalg.eigvalsh(average), np.repeat(SPECTRUM, (2, 8, 18, 2)),
                               atol=1e-12)
    arrival = np.abs(p)**2*15
    np.testing.assert_allclose(arrival, (1+g.bearings @ g.bearings.T)/30, atol=1e-12)
    r = p[:, g.origin]*sqrt(15)
    target = int(g.bearings[:, 2].argmin())
    vertex = next(int(t) for t in g.turns if g.dest[t, g.origin] != g.origin)
    turns = [abs((np.linalg.matrix_power(ops[vertex], n) @ r)[target])**2 for n in (1, 2)]
    x, y = ops[32], ops[86]
    success = float(np.linalg.norm(selector(ops)[:, g.origin])**2)
    return dict(origin=g.origin, opposite=target, vertex=vertex, probabilities=turns,
                ratio=turns[1]/turns[0], herald=success, counts=counter(turns, success),
                order_minus=float(np.linalg.norm((x@y-y@x)@r)**2/4))


if __name__ == "__main__":
    print(json.dumps(readout(), allow_nan=False))
