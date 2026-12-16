"""Distribution of the electric work of a delayed charged probe on a preloaded cell."""

from dataclasses import dataclass
from functools import lru_cache

import networkx as nx
import numpy as np

from .....reciprocal_seam.electric import swap_term
from .... import dynamics as law
from .clock import CELL_SEAMS, E, N, STOPS, transfer

EDGES = np.array(CELL_SEAMS)
LEFT, RIGHT = EDGES.T
INCIDENCE = (np.eye(N)[LEFT]-np.eye(N)[RIGHT]).T
SIGN = np.array([-1, 0, 1])


def load(start, end, detour):
    """A separate lower moves by full swaps and is withdrawn at the last port."""
    g = nx.Graph(list(CELL_SEAMS))
    path = nx.shortest_path(g, start, end)
    if detour and start != end:
        g.remove_edge(*path[:2])
        path = nx.shortest_path(g, start, end)
    field = np.zeros(E, dtype=int)
    for a, b in zip(path, path[1:]):
        edge = tuple(sorted((a, b)))
        k = CELL_SEAMS.index(edge)
        x, y = (5, 0) if a < b else (0, 5)
        step = swap_term(x, y, field[k])
        if (step.left, step.right) != (y, x):
            raise ArithmeticError("Preload transfer failed")
        field[k] = step.flux
    if not np.array_equal(INCIDENCE @ field, 3*(np.eye(N)[start]-np.eye(N)[end])):
        raise ArithmeticError("Preload endpoints")
    return field//3


def docking():
    """Source and sink are separate external blanks, including for a zero-length route."""
    entrance, exit_link = swap_term(5, 0, 0), swap_term(5, 0, 0)
    if any((swap.left, swap.right) != (0, 5) for swap in (entrance, exit_link)):
        raise ArithmeticError("Source or sink failed")
    return (entrance.flux**2+exit_link.flux**2)/18


@lru_cache(maxsize=2)
def voltage(detour):
    """Probabilities of −3, 0, +3 on each link, given the first terminal port."""
    f = np.array([[load(i, j, detour) for j in range(N)] for i in range(N)])
    return (f[..., None] == SIGN).mean(axis=1)


def propagate(t):
    """Marginal law of (port, signed transfers on e), separately for every e."""
    if t < 0:
        raise ValueError("Negative delay")
    # Axes are e, signed count, launch, terminal. The electric field is three times the count.
    joint = np.zeros((E, 2*t+1, N, N))
    joint[:, t] = np.eye(N)
    k = transfer(5)
    pick = np.arange(E)
    for _ in range(t):
        result = joint @ k
        for a, b, delta in ((LEFT, RIGHT, 1), (RIGHT, LEFT, -1)):
            move = joint[pick, :, :, a]/(2*E)
            result[pick, :, :, b] += np.roll(move, delta, axis=1)-move
        joint = result
    return joint


def blank(t):
    """Mean electric work from the start to t and at the next attempt."""
    values = np.linalg.eigvalsh(transfer(5))
    changes = [1/40+np.mean(values**k)/60 for k in range(t+1)]
    return float(sum(changes[:-1])), float(changes[-1])


def next_prices(joint):
    """The full v5 final contact sees both the earlier flux and the signed preload."""
    t = joint.shape[1]//2
    work = np.arange(-t-1, t+2)+.5
    prices = np.zeros((N, E, 3, len(work)+1))
    pick = np.arange(E)
    for sign, stock, start in ((1, (5, 0), LEFT), (-1, (0, 5), RIGHT)):
        entering = joint[pick, :, :, start].transpose(2, 0, 1)
        for u, s in enumerate(SIGN):
            for h, n in enumerate(range(-t, t+1)):
                moved, = (r for r in law.write(*stock, 3*(s+n)) if r.left != stock[0])
                location = t+1+sign*(s+n)
                if (moved.flux != 3*(s+n+sign) or
                        law.price(moved) != work[location] or
                        abs(abs(moved.amplitude)**2-.5) > 1e-14):
                    raise ArithmeticError("Price rule")
                prices[:, :, u, location] += entering[:, :, h]/(2*E)
    prices[:, :, :, -1] = 1/E-prices.sum(axis=-1)
    return np.r_[work, 0.], prices


@dataclass
class Bank:
    work: np.ndarray
    hist: np.ndarray
    initial: np.ndarray
    loaded: np.ndarray
    spent: float
    increment: float

    def contrast(self):
        return E*((self.hist[0]-self.hist[1]) @ self.work)


def bank(t, detour=False, joint=None):
    """Keep both current directions and all zero-price outcomes in each histogram."""
    if joint is None:
        joint = propagate(t)
    arrivals = joint.sum(axis=1)
    port = arrivals[0]
    if not np.allclose(arrivals, np.linalg.matrix_power(transfer(5), t), rtol=0, atol=1e-12):
        raise ArithmeticError("Wrong terminal marginal")
    w, prices = next_prices(joint)
    past = joint.sum(axis=3)
    turns = np.arange(-t, t+1)
    moment = np.einsum("ehv,h->ve", past, turns)
    second = np.einsum("ehv,h->ve", past, turns**2)
    spent, increment = blank(t)
    if np.max(abs(second.sum(axis=1)/2-spent)) > 1e-11:
        raise ArithmeticError("Wrong electric history")
    # First launch u determines a distribution of preloads. Second launch v is independent.
    prob = np.einsum("uy,yes->ues", port, voltage(detour))
    initial = (prob @ (SIGN**2)).sum(axis=1)/2
    loaded = (prob @ SIGN) @ moment.T
    hist = np.array([np.einsum("ues,vesh->uvh", pre, prices, optimize=True)
                     for pre in (prob, prob[:, :, ::-1])])
    if np.min(hist) < -1e-12 or np.max(abs(hist.sum(axis=-1)-1)) > 1e-12:
        raise ArithmeticError("Invalid work histograms")
    if np.max(abs((hist @ w).mean(axis=0)-increment)) > 1e-11:
        raise ArithmeticError("Opposed means omit earlier work")
    return Bank(w, hist, initial, loaded, spent, increment)


if __name__ == "__main__":
    for delay in STOPS:
        traces = propagate(delay)
        for alternate in (False, True):
            meter = bank(delay, alternate, traces)
            print(delay, alternate, meter.spent, meter.increment, meter.initial.mean(),
                  meter.loaded.max(), np.max(meter.contrast()))
