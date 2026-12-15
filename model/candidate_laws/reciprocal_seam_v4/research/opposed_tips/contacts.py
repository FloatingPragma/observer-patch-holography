"""Compare signed exchanges and terminal fields before subtracting the parked work."""

from math import cos, sin

import numpy as np
from scipy.linalg import block_diag

from ...dynamics import RATE
from ..charged_tip import tip
from ..chart_links import graph
from ..flux_turns import turns
from . import terminals

N = len(tip.I)
I = np.eye(2*N)
Z = np.diag([1, -1])
ORIGIN = (0., 0., 0.)


def axis(j):
    """Both positions of the weak input have the same left half turn."""
    return np.kron(np.eye(2), 1j*graph.generator(turns.axes()[j], left=True))


def compare(u):
    blank = np.zeros_like(u)
    return np.block([[blank, u], [u.conj().T, blank]])


def signs(p=ORIGIN, label=5, *, lift=None, follow=True):
    """Return one involution per flag. Reading the negative flag costs twice the gain."""
    if label not in (4, 5):
        raise ValueError("Signed half turns require a weak stock")
    move, home = tip.contact(label, lift=lift)
    for probe in (move, tip.I-home):
        yield -np.kron(Z, tip.I)
        yield np.kron(Z, probe)
    for j, k in zip(range(3), p, strict=True):
        shift = cos(k)*tip.I-1j*sin(k)*axis(j)
        if not follow:
            shift = tip.I
        yield -compare(tip.I)
        yield compare(shift)


def field(f, label=5, reverse=True):
    return np.kron(np.diag(terminals.prices(f, label, reverse)), graph.I)


def release(p=ORIGIN, f=0, label=5, *, reverse=True, **settings):
    """One parked stock has the two opposite outcomes at each of five comparisons."""
    return field(f, label, reverse)-RATE*sum(signs(p, label, **settings))


def compressed(p=ORIGIN, f=0, label=5):
    """Check the balanced sign sum against the single active electric link."""
    a = tip.release(label, f)-tip.cable(label, f).electric[0]*tip.I
    u = sum((1-cos(k))*tip.I+1j*sin(k)*axis(j)
            for j, k in zip(range(3), p, strict=True))
    return block_diag(a, -a)+RATE*compare(u)


def reading(x, p=ORIGIN, f=0, label=5):
    probabilities = [float(np.linalg.norm(x-s @ x)**2/4) for s in signs(p, label)]
    electric = float(np.vdot(x, field(f, label) @ x).real)
    return dict(negative=probabilities, field=electric,
                price=electric+2*RATE*(sum(probabilities)-5))


def spatial(p):
    terms = [2*sin(x/2)**2 for x in p]
    a, b, c = terms
    return 2*(a+b+c+a*b+a*c+b*c)


def audit(p, f, label=5):
    h = release(p, f, label)
    rest = np.linalg.eigvalsh(tip.release(label, f))-tip.cable(label, f).electric[0]
    target = np.sqrt(rest**2+RATE**2*spatial(p))
    spec = np.linalg.eigvalsh(h)
    error = np.max(abs(np.sort(np.r_[-target, target])-spec))
    return dict(pitch=p, field=f, label=label, split=float(spec[N]), opposite=float(-spec[N-1]),
                spectral_error=float(error), matrix_error=float(np.linalg.norm(h-compressed(p, f, label))))
