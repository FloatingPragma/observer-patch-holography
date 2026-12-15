"""Meter a transfer into one store by exchanging three dimer signs and an electric record."""

from math import sqrt

import numpy as np
from scipy.linalg import expm

from ...dynamics import PHASE_DENOMINATOR, RATE, WORK_PER_PHASE, Sector
from ....reciprocal_seam.electric import ElectricField, swap_term
from .contacts import SITES, port, REST
from .occupied import sea


def clock():
    """Two receivers each read the arrival on an independent neutral contact."""
    fingers = [Sector([(i, i+1)], {i: 4, i+1: 0}, [0]) for i in (0, 2)]
    return [[float(c.distribution(n)[(0, 4)]) for c in fingers] for n in range(5)]


def supply(r):
    """Three independent neutral signs and one static chain at zero or full displacement."""
    if not isinstance(r, int) or r < 0:
        raise ValueError("Use a nonnegative integer range")
    neutral = Sector([(0, 1)], {0: 4, 1: 0}, [0])
    diff = np.array([1., -1.])/sqrt(2)
    same = np.array([1., 1.])/sqrt(2)
    price = neutral.work(diff, [0])["total"] - neutral.work(same, [0])["total"]
    edges = tuple((j, j+1) for j in range(r))
    field = ElectricField(edges)
    for i, j in edges:
        field.apply_term(i, j, swap_term(5, 0, field.read(i, j)))
    return 3*price/WORK_PER_PHASE, sum(field.read(*edge)**2 for edge in edges)/PHASE_DENOMINATOR


def launch(s, hole):
    """Store index is the last row. Occupation controls the high record of the meter."""
    v = sea(s)
    v[:, :2] = port(REST, s.dim == 10)[:, 2:]
    ref = np.pad(v, ((0, 1), (0, 0)))
    rest = port(REST, s.dim == 10)[:, 2 if hole else 0]
    target = np.column_stack([ref[:, 1:] if hole else ref, np.r_[rest, 0]])
    occupied = np.column_stack([target[:, :-1], np.eye(len(ref))[:, -1]])
    if hole:
        return target, occupied
    return occupied, target


def expose(s, r, *, store=0, hole=False, site=0, gain=RATE/32, duration=512, reverse=False):
    """Compare every occupied mode with the target, retaining all off-resonant motion."""
    if store not in (0, 1) or not 0 <= site < SITES:
        raise ValueError("Select an enrolled address")
    if s.dim != 2 or s.tree.stock != 5:
        raise ValueError("Use the selected occupied route of a lower")
    neutral, electric = supply(r)
    raw = s.prices[-2+store]
    coupling = np.zeros(s.h.shape[0])
    coupling[2*(site + SITES*int(hole))] = gain
    free = np.pad(s.h.toarray(), ((0, 1), (0, 1)))
    free[-1, -1] = raw+neutral+electric
    h = free.copy()
    h[-1, :-1] = h[:-1, -1] = coupling
    initial, target = launch(s, hole)
    if reverse:
        initial, target = target, initial
    out = expm(-1j*duration*h) @ initial
    overlap = target.conj().T @ out
    success = abs(np.linalg.det(overlap))**2
    p0, p1 = [np.linalg.norm(v[-1])**2 for v in (initial, out)]
    change = p1-p0
    dh = out @ out.conj().T-initial @ initial.conj().T
    de = float(s.prices[:-2] @ dh.diagonal()[:-1].real.reshape(-1, 2).sum(axis=1))
    guide = np.trace(s.h @ dh[:-1, :-1]).real
    switch = -2*np.vdot(coupling, dh[:-1, -1]).real
    return dict(range=r, success=float(success), transfer=float(abs(change)),
                field=de, exchange=float(guide-de), store=float(raw*change),
                neutral=float(neutral*change), battery=float(electric*change),
                switch=float(switch))
