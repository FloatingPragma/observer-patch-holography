"""Field work, signed source exchange and a clock against an equal-price store."""

from math import asin

import numpy as np
from scipy.linalg import expm

from . import motion, supply


def native():
    """One charged edge, no extra bookings. Its two positions have unequal fields."""
    a, b = 1597151118, 1597151106
    # This isolated replica uses local slots, not a purported contact between homes.
    law = supply.dynamics.Sector([(0, 1)], {0: 5, 1: 0}, [0])
    h = law._generator(law.layers[0])
    return dict(observers=[a, b], written=law.fluxes, cost=law.electric,
                prices=np.linalg.eigvalsh(h), work_unit=supply.dynamics.WORK_PER_PHASE)


def conversion(cost, cells, bias):
    """Every occupied cell discharges by a signed transfer."""
    credit = -cells*supply.price((bias,))[0]
    g = supply.dynamics.RATE
    change = np.diag([0., cost-credit])
    pulse = np.array([[0., g], [g, 0.]])
    u = expm(-2j*(change+pulse))
    y = u[:, 0]
    p = float(abs(y[1])**2)
    controller = float(-np.vdot(y, pulse @ y).real)
    if abs(p*(cost-credit)-controller) > 1e-12:
        raise ValueError("Check controller work")
    # Reverse by running the same booking twice on the resonant pair.
    restored = u @ y
    return dict(cells=cells, supply=p*credit, bill=p*cost, switch=controller,
                acceptance=p, reverse_error=float(abs(restored[1])))


def clock(rng, cost):
    """A quadrature return after six continuing counts in the storage comparison."""
    n = 6
    if not 0 <= n*cost < np.pi/2:
        raise ValueError("The calibrated range needs a shorter wait")
    hits = int(motion.draw(rng, (1+np.sin(n*cost))/2))
    bounds = [asin(2*(hits/motion.COPIES+sign*motion.pad())-1)/n for sign in (-1, 1)]
    return dict(hits=hits, interval=bounds)


def compare(bias, rng, source):
    a, b = supply.price(bias)
    if not a < 0 < b:
        raise ValueError("No half-filled reference at the storage zero")
    prices = dict(add=b, remove=-a, promote=b-a)
    return dict(prices=prices, centre=(b+a)/2, half=(b-a)/2,
                returns={k: clock(rng, v) for k, v in prices.items()},
                battery={k: conversion(v, 2 if k == "promote" else 1, source)
                         for k, v in prices.items()})
