"""Interfere the unspent source with a reversible emission after separate local exposures."""

from math import log, sqrt

import numpy as np
from scipy.stats import binom

from ...dynamics import PHASE_DENOMINATOR
from ..balanced_tip.echo import exposure
from ..open_guide.return_clock import line
from . import return_plan as plan
from . import source

UNIT = 1/PHASE_DENOMINATOR


def prepare(pair, case):
    even = UNIT if case == "even" else 0.
    odd = UNIT if case == "odd" else 0.
    x, y = pair.launch(0, even=even, odd=odd)
    a, b = [source.rotate(arm[1]) for arm in pair.arms]
    return a @ (pair.add @ x.ravel()).reshape(y.shape) @ b.T, a @ y @ b.T


def spectrum(device, active):
    if active:
        return np.linalg.eigh(exposure(device, 0, 0).toarray())
    # Holding the exchange leaves the electric fields live.
    return device.raw[:, 0]/PHASE_DENOMINATOR, np.eye(len(device.book.words))


def rates(pair, case, setting, trial, *, copied=False, analyser=0.):
    """Four comparison outputs and a separate refusal on each quadrature."""
    x, y = trial
    a, b = setting
    left, right = [arm[1] for arm in pair.arms]
    e, u = spectrum(left, a)
    f, v = spectrum(right, b)
    delta = UNIT*(2*(case == "even")+(a-b)*(case == "active")+a*b*(case == "joint"))
    j = np.arange(plan.DELAYS+1)
    t = np.add.outer(plan.OFFSETS, j).ravel()
    phases = np.exp(-1j*t[:, None, None]*(e[:, None]+f[None, :]+delta))
    z = u @ (phases*(u.T @ y @ v)) @ v.T
    i, k = [arm.book.words % 4 == 1 for arm in (left, right)]
    # Only two occupied homes can be converted back. Other marks remain in the data.
    stay = np.linalg.norm(x)**2
    hit = (abs(z[:, i][:, :, k])**2).sum(axis=(1, 2))
    overlap = np.einsum("ab,tab->t", x.conj(), z)
    if analyser:
        overlap *= np.exp(-1j*analyser*t)
    if copied:
        overlap[:] = 0.
    p = (stay+hit)/2
    out = np.stack((p+overlap.real, p-overlap.real, 1-2*p,
                    p-overlap.imag, p+overlap.imag, 1-2*p), axis=1)
    if np.min(out) < -1e-10:
        raise ValueError("Invalid reversal comparison")
    probabilities = np.einsum("ijkl,j->ikl", out.reshape(len(plan.OFFSETS), len(j), 2, 3),
                              binom.pmf(j, plan.DELAYS, .5))
    return np.clip(probabilities, 0., 1.)


def sample(account):
    forecast = plan.predict(account)
    n = plan.TRIALS
    rng = np.random.default_rng(plan.SEED)
    count = len(plan.CASES)*len(plan.SETTINGS)*len(plan.OFFSETS)*6
    error = sqrt(log(2*count/.01)/(2*n))+1e-7
    pair = source.Pair()
    rows = []
    for case in plan.CASES:
        trial = prepare(pair, case)
        blocks = []
        for setting in plan.SETTINGS:
            p = rates(pair, case, setting, trial)
            k = np.array([[rng.multinomial(n, v/sum(v)) for v in group] for group in p])
            price = line(k[:, :, :2].reshape(-1, 4), n, error)
            blocks.append(dict(setting=setting, counts=k.tolist(), price=price))
        prices = [item["price"] for item in blocks]
        readings = plan.signals(prices)
        readings["both"] = plan.contrast(prices, (-1, 0, 0, 1))
        expected, = [r for r in forecast if bool(r["even"]) == (case == "even")]
        passed = {key: bool(a <= expected[key][1] and b >= expected[key][0])
                  for key, (a, b) in readings.items()}
        rows.append(dict(case=case, blocks=blocks, readings=readings, passed=passed))
    return dict(seed=plan.SEED, trials=n, count=count, error=error, forecast=forecast, rows=rows)


def controls():
    """Keep distinct explanations tied if all three outcomes at both signs agree."""
    pair = source.Pair()
    trial = prepare(pair, "ordinary")
    other = prepare(pair, "odd")
    residuals = []
    for a, b in plan.SETTINGS:
        setting = a, b
        x = rates(pair, "ordinary", setting, trial)
        y = rates(pair, "odd", setting, other)
        z = rates(pair, "active", setting, trial)
        w = rates(pair, "ordinary", setting, trial, analyser=UNIT*(a-b))
        copied = rates(pair, "ordinary", setting, trial, copied=True)
        residuals.append(dict(setting=setting, odd=float(abs(x-y).max()),
                              phase=float(abs(z-w).max()),
                              copied=float(abs(copied[:, :, 0]-copied[:, :, 1]).max())))
    return residuals
