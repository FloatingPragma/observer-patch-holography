"""What can hide a fast Spindle clock when the public field carries the impulse?"""
from itertools import product
import json
from math import ceil, log, pi, sqrt

import numpy as np
from flint import arb, ctx
from scipy.optimize import brentq
from scipy.stats import chi2

from . import charged_flight as cf, feedback, reciprocal, shifted_flight, thermal
from ..unison_loom import surface


def vertices(weight, lower):
    """Extrema on the minimum weighted mean section of the unit cube."""
    if not 0 < lower < 1 or min(weight) <= 0:
        raise ValueError("unresolved transfer")
    out = []
    for i, w in enumerate(weight):
        for other in product((0., 1.), repeat=len(weight)-1):
            b = np.insert(other, i, 0.)
            b[i] = (lower-weight @ b)/w
            if 0 <= b[i] <= 1:
                out.append(b)
    return np.array(out)


def coefficients(rows):
    """Diagonalize only the pointer covariance. Use the same basis on the data."""
    cov = np.array([r["meter"] for r in rows])
    gram = np.array([r["gram"] for r in rows])
    eigen, axes = np.linalg.eigh(cov)
    observed = np.diagonal(axes.transpose(0, 2, 1) @ gram @ axes, axis1=1, axis2=2)
    if np.min(eigen) <= 0 or np.min(observed) < 0:
        raise ArithmeticError("invalid projected residuals")
    return eigen, observed


def profile(groups, bands, lower):
    """Keep the original four bands even when one has unusually little scatter."""
    weight = np.array([a["precision"] for a in bands.values()])
    weight /= weight.sum()
    theta = np.array([max(r["theta"] for r in items) for items in groups])
    data = [coefficients(rows) for rows in groups]
    eigen, energy = [np.stack(column) for column in zip(*data, strict=True)]
    df = np.array([2*sum(r["modes"] for r in rows) for rows in groups])
    cut = chi2.ppf(.025, df.sum())
    points = vertices(weight, lower)

    def totals(x, choices):
        variance = x*choices/(3*theta)
        return (energy/(eigen+variance[:, :, None, None])).sum(axis=(1, 2, 3))

    def limit(choices):
        def difference(x):
            return totals(x, choices).max()-cut

        if difference(0.) < 0 or difference(100.) >= 0:
            raise ArithmeticError("no finite crossing in the bracket")
        z = brentq(difference, 0., 100.)
        return dict(limit=z, witness=choices[totals(z, choices).argmax()].tolist(),
                    rates={name:ceil(u/z) for name, u in
                           {"ordinary":thermal.NOMINAL, "turn":2*pi/log(3),
                            "consent":750/(2*pi)}.items()})

    observed = (energy/eigen).sum(axis=(1, 2))
    tails = chi2.cdf(observed, df)
    return dict(variable=limit(points), unit=limit(np.ones((1, len(groups)))),
                vertices=len(points), dof=int(df.sum()), cutoff=float(cut),
                native=observed.tolist(), tails=tails.tolist(),
                combined=float(chi2.cdf(observed.sum(), df.sum())))


def quiet(groups, bands, lower):
    """Separate limits without using a minimum pointer variance."""
    weights = np.array([a["precision"] for a in bands.values()])
    weights /= weights.sum()
    caps = []
    for rows in groups:
        cut = chi2.ppf(reciprocal.BALL, 2*sum(r["modes"] for r in rows))
        caps.append(3*max(r["theta"] for r in rows)*sum(r["projected"] for r in rows)/cut)
    def gap(z):
        return weights @ np.minimum(1., np.array(caps)/z)-lower
    end = brentq(gap, min(caps), max(caps)/lower+1.)
    return dict(variable=end, unit=min(caps), caps=caps)


def budget(info):
    """Uniform coefficients for the whole delivery at q >= K*u, K >= 1."""
    mesh = surface.frame(info)
    swaps, paths = feedback.paths(info, mesh)
    hand = np.zeros(len(paths))
    trace = 0.
    for band in thermal.BANDS:
        k, alpha = mesh["k"][band][0], mesh["alpha"][band][0]
        if not 2*np.arcsin(k/6) > .17:
            raise ValueError("untested angle")
        first, kicks = thermal.field.response(len(paths), k, alpha)
        # delta <= (3 UU' + VV'/4)/K in positive semidefinite order.
        a = np.sum((first.T @ first)**2)
        b = np.sum((first.T @ kicks)**2)
        c = np.sum((kicks.T @ kicks)**2)
        trace += paths[:, :, band].shape[-1]*(9*a+1.5*b+c/16)
        variance = (3*(first[1::3]**2).sum(1)+(kicks[1::3]**2).sum(1)/4)
        hand += variance*alpha/(thermal.field.S*k*k)*(paths[:, :, band]**2).sum((1, 2))
    return dict(exchanges=swaps, analogue=24*len(paths), squared=float(trace),
                coupling=float(5/12*np.sqrt(hand).sum()))


def shifted_example(analogue, hand):
    """Power shared by both schedules, for both sizes and bands."""
    with ctx.workprec(512):
        u = (2*shifted_flight.TURNS*arb.pi()+arb.pi()/6)/arb(3).log()
        power = int((10**34*u).ceil().unique_fmpz())
        if not (power-1 < 10**34*u <= power):
            raise ArithmeticError("indeterminate power")
    if not (analogue < 11362 and hand < 1044):
        raise ArithmeticError("joint disturbance exceeds the budget")
    return dict(power=power, analogue=analogue/10**34, hand=hand/10**17)


def report():
    early, impulse, cost = {}, {}, {}
    for key, record in cf.bookings().items():
        info, _, _ = cf.delivery(key)
        early[key] = thermal.panel(key, record)
        impulse[key] = reciprocal.trial(key, record, early[key])
        cost[key] = budget(info)
    bands, groups = {}, []
    for level in ("L1", "L2"):
        for i in range(2):
            rows = [r["bands"][i] for k, r in early.items() if k.startswith(level)]
            r = reciprocal.grouped(impulse, level, i)
            groups.append(rows)
            bands[f"{level}_{i+1}"] = r
    gain = reciprocal.summarize(impulse, bands, "")
    bounds = dict(quiet=quiet(groups, bands, gain["lower"]),
                  meter=profile(groups, bands, gain["lower"]))
    a = sqrt(sum(r["squared"] for r in cost.values())/8)
    b = sum(r["coupling"] for r in cost.values())
    return dict(bands=bands, lower=gain["lower"], bounds=bounds, cost=cost,
                analogue=a, hand=b, exchanges=sum(r["exchanges"] for r in cost.values()),
                reports=sum(r["analogue"] for r in cost.values()),
                shifted=shifted_example(a, b))


if __name__ == "__main__":
    print(json.dumps(report(), indent=2, allow_nan=False))
