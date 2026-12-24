"""What can a sign predict about the electric impulse in its own write?"""
import json

import numpy as np
from scipy.special import ndtr

from . import charged_flight as cf, clock, feedback, thermal
from ..unison_loom import surface


def remove_current(paths, current):
    """Project a write's path vectors off its own measured current direction."""
    norm = np.linalg.norm(current, axis=1, keepdims=True)
    along = current/np.where(norm > 0, norm, 1.)
    return paths-(paths*along).sum(axis=1, keepdims=True)*along


def prepare(key):
    info, tape, signs = cf.delivery(key)
    basis = surface.frame(info)
    fields = surface.forcing(info, tape, basis)
    swaps, paths = feedback.paths(info, basis)
    # Keep only triggers for the forecast.
    d = clock.design(info, tape["lo"][:clock.STOP]-tape["hi"][:clock.STOP],
                     signs[:clock.STOP] != 0)
    d = d[~d["stay"]]
    where = (d["write"]-1, d["receiver"])
    a = d["poly"] @ np.exp(-1j*clock.LOW*np.arange(clock.STOP+1))
    b = d["high"]*np.exp(-1j*clock.LOW*clock.RHO*d["age"])
    g = abs(a)**2-abs(b)**2
    p = abs(a+b)**2
    if not (np.all((0 < p) & (p < 1)) and np.all(g*g <= p*(1-p)+1.e-10)):
        raise ValueError("unusable sign forecast")
    k = basis["k"]
    sd = np.sqrt(3*(2+basis["alpha"]*(thermal.field.H*k)**2))
    impulse = (tape["close"]-(tape["lo"]+tape["hi"])/2) @ basis["P"]
    delta = (impulse+thermal.field.H*k*fields["g"]-fields["j"])/sd
    rows, _ = cf.traces(info, signs != 0)
    rows = rows[(rows["write"] <= clock.STOP) & (rows["hops"] > 0)]
    if not (np.array_equal(rows["write"], d["write"])
            and np.array_equal(rows["end"], d["receiver"])):
        raise ArithmeticError("wrong endpoint")
    kept = (rows["opening"] == rows["closing"]) & (rows["closing"] != 0)
    # Full-release leverage requires neither hand amplitudes nor link extrapolation.
    every = paths/sd
    total = np.sum(every**2, axis=(0, 1))
    return dict(write=where[0], paths=every[where], current=fields["j"]/sd,
                exchanges=swaps, total=[float(total[b].sum()) for b in thermal.BANDS],
                impulse=delta, g=g, p=p, charged=kept, signs=signs[where] > 0)


def panel(a, mask, project=True):
    w = a["write"][mask]
    p, g = a["p"][mask], a["g"][mask]
    correction = (a["signs"][mask]-p)*g/(p*(1-p))
    out = []
    for band in thermal.BANDS:
        path = a["paths"][mask, band]
        j = a["current"][:, band]
        if project:
            path = remove_current(path, j[w])
        detector = np.zeros_like(j)
        np.add.at(detector, w, correction[:, None]*path)
        length = (path**2).sum(axis=1)
        out.append(dict(score=float((detector*a["impulse"][:, band]).sum()),
                        observed=float((detector**2).sum()),
                        information=float(length @ (g*g/(p*(1-p)))),
                        ceiling=float(length.sum())))
    return dict(signs=len(w), bands=out)


def combine(rows, bands=(0, 1)):
    """Sum disjoint write and band contributions before normalizing."""
    blocks = [r["bands"][i] for r in rows for i in bands]
    totals = {k:sum(b[k] for b in blocks) for k in blocks[0]}
    if not totals["observed"] > 0:
        raise ValueError("no residual sign contrast")
    z = totals["score"]/np.sqrt(totals["observed"])
    return dict(signs=sum(r["signs"] for r in rows), **totals, z=float(z),
                upper=float(ndtr(-z)), unit=float(5/12*np.sqrt(totals["information"])),
                largest=float(5/12*np.sqrt(totals["ceiling"])))


def report():
    rows = {k: prepare(k) for k in cf.bookings()}
    full = {k:panel(a, slice(None)) for k, a in rows.items()}
    all_rows = list(full.values())
    results = dict(all=combine(all_rows), dipole=combine(all_rows, (0,)),
                   quadrupole=combine(all_rows, (1,)),
                   first=combine([panel(a, a["write"] == 0) for a in rows.values()]),
                   charged=combine([panel(a, a["charged"]) for a in rows.values()]),
                   unit_gain=combine([panel(a, slice(None), False) for a in rows.values()]))
    size = np.sum([a["total"] for a in rows.values()], axis=0)
    # Use the largest rounded quiet cap in all four bands. No public q is required.
    limit = (5/12)*np.sqrt(size.sum())*.111405*(2*np.pi/7500)
    return dict(panels=results, runs={k:combine([v]) for k, v in full.items()},
                all_exchanges=sum(a["exchanges"] for a in rows.values()),
                full_ceiling=size.tolist(), fast=float(limit))


if __name__ == "__main__":
    print(json.dumps(report(), indent=2, allow_nan=False))
