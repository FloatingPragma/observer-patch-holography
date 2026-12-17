"""Infer neutral exchange, launch overlap and fresh work from position counts only."""

from math import log, sqrt

import numpy as np

from . import native


COPIES = 2**30
RISK = .0002
PANEL = list(range(6, 121, 3))
ERROR = 1e-8


def coordinates(operators):
    a = np.asarray(operators).reshape(len(operators), -1)
    return np.column_stack((a.real, a.imag))


def panel(visitor):
    return np.stack([e for t, e in visitor.panel(max(PANEL)) if t in PANEL])


def targets(lower, colour):
    return dict(Q=native.neutral.Q, uniform=native.UNIFORM, **native.held(lower),
                colour=native.held(colour)["total"])


def fit(effects, operators):
    """Use operator equalities. There is no frequency data in this solve."""
    a = coordinates([native.neutral.ID]+list(effects.reshape(-1, 20, 20)))
    b = coordinates(list(operators.values()))
    c, _, rank, _ = np.linalg.lstsq(a.T, b.T, rcond=1e-10)
    residual = np.linalg.norm(a.T @ c-b.T, axis=0)
    if rank != 132 or max(residual) >= ERROR:
        raise ValueError("Check rank and calibration")
    return dict(zip(operators, c.T))


def law(effects, rho):
    p = np.einsum("...ij,ji->...", effects, rho).real
    np.testing.assert_allclose(p.sum(axis=1), 1., rtol=0, atol=1e-12)
    if min(p.ravel()) < -1e-12:
        raise ValueError("Negative probability")
    return np.maximum(p, 0.)


def observe(freq, c):
    weights = c[1:].reshape(freq.shape)
    value = c[0]+np.sum(weights*freq)
    gain = np.linalg.norm(np.ptp(weights, axis=1))
    radius = gain*sqrt(log(2/RISK)/(2*COPIES))+ERROR
    return dict(estimate=value, radius=radius, gain=gain)


def bank(effects, coefficients, operators, rho, stream):
    rng = np.random.default_rng([2026120202, 1370899760, stream])
    counts = np.stack([rng.multinomial(COPIES, row) for row in law(effects, rho)])
    estimates = {name: observe(counts/COPIES, c) for name, c in coefficients.items()}
    for name, op in operators.items():
        estimates[name]["direct"] = float(np.trace(op @ rho).real)
    hits = int(rng.binomial(COPIES, estimates["home"]["direct"]))
    radius = sqrt(log(2/RISK)/(2*COPIES))
    return dict(counts=counts, readings=estimates, held_hits=hits, held_radius=radius)


def experiment(lower, colour):
    effects = panel(lower)
    ops = targets(lower, colour)
    c = fit(effects, ops)
    # The complement pair agrees on Q but is resolved by higher position correlations.
    identity = native.neutral.ID
    arms = dict(uniform=native.UNIFORM, mixture=identity/20,
                plus=(identity+identity[::-1])/20, minus=(identity-identity[::-1])/20)
    readings = {k: bank(effects, c, ops, rho, i) for i, (k, rho) in enumerate(arms.items())}
    changed = native.launch(5, priced=False)
    alternative = changed.positions(changed.evolve(153, changed.injection))[-1]
    controls = panel(changed)
    settings = [observe(law(controls, rho), c["home"]) for rho in arms.values()]
    for row, rho in zip(settings, arms.values()):
        row["direct"] = float(np.trace(alternative @ rho).real)
    return dict(copies=COPIES, visits=PANEL, arms=readings, inactive=settings,
                reader=c)
