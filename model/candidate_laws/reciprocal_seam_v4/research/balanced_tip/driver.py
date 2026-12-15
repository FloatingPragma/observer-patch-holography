"""An autonomous colour crosses the charged guide while the signal is in flight."""

from math import log, sqrt

import numpy as np
from scipy.sparse import bmat, diags

from ...dynamics import PHASE_DENOMINATOR, RATE, Sector
from ..matched_supply import local_work
from ..open_guide.balance import calibrate
from . import plan
from .contact import Guide, record


def transpose(s, start, i, j):
    """Exchange two ends and restore every interior label."""
    k = start
    for edge in (*range(i, j), *range(j-2, i-1, -1)):
        k = s.swaps[edge, k]
    return k


def route(stop):
    """Compute each price from registered swaps, including the colour in transit."""
    if stop not in (4, 6):
        raise ValueError("The destination must remain free on every guide word")
    reports = []
    for t in (0, 1):
        a = record(t, 0, 0, 3)
        labels = (1, *a.stocks[:5], 0)
        edges = [(i, i+1) for i in range(6)]
        s = Sector(edges, dict(enumerate(labels)), (1, *a.fields[:4], 0))
        end = transpose(s, 0, 0, stop)
        if s.words[end][stop] != 1 or transpose(s, end, 0, stop) != 0:
            raise ValueError("Colour failed to return")
        # H to T and Q to S. Repeat with the colour already at the receiver.
        def flip(i):
            return transpose(s, s.swaps[1, i], 3, 5)

        other = record(1-t, 0, 0, 3)
        if (s.words[flip(0)] != (1, *other.stocks[:5], 0)
                or s.fluxes[flip(0)] != (1, *other.fields[:4], 0)
                or flip(end) != transpose(s, flip(0), 0, stop)):
            raise ValueError("The driver writes a route record")
        start, finish = s.fluxes[0], s.fluxes[end]
        delta = sum(y*y-x*x for x, y in zip(start, finish, strict=True))
        reports.append(dict(tip=t, start=start, end=finish, change=delta))
    return reports


def generator(c, report, *, signed=False):
    """Joint generator on both colour positions and all occupied guide words."""
    bits = c.book.occupied[:, 1]
    h = c.generator(0)
    # Omit the same g I on both colour positions.
    gain = -RATE*diags(1.-2*bits if signed else np.ones(len(bits)))
    bill = np.array([r["change"] for r in report])[bits]/PHASE_DENOMINATOR
    return bmat([[h, gain], [gain, h+diags(bill)]], format="csr")


def rates(c, h, arms):
    """Joint terminal outcomes for colour arrival and far contact total in {0,1,2}."""
    all_rates = []
    for k, x in enumerate(arms):
        selected = np.flatnonzero(c.book.left == k)
        ids = np.r_[selected, selected+len(x)]
        e, v = np.linalg.eigh(h[ids][:, ids].toarray())
        start = np.r_[x, np.zeros_like(x)][ids]
        y = (np.exp(-1j*np.outer(plan.PROBE_COUNTS, e))*(start @ v)) @ v.T
        n = c.book.occupied[selected, :2].sum(axis=1)
        code = np.r_[n, 3+n]
        all_rates.append([np.bincount(code, weights=abs(a)**2, minlength=6) for a in y])
    return np.array(all_rates)


def sample():
    rng = np.random.default_rng(plan.PROBE_SEED)
    n = plan.TRIALS
    cal = calibrate(n, rng)
    targets = plan.driver(cal)
    left = plan.forecast()[0]
    c = Guide((0,)*6)
    arms, _ = local_work.prepare(c, (0, 0), spread=False)
    error = sqrt(log(2*3*2*(len(targets)+1)/.01)/(2*n))+1e-8
    rows = []
    for stop, signed in ((4, False), (6, False), (4, True)):
        reports = route(stop)
        p = rates(c, generator(c, reports, signed=signed), arms)
        if np.max(abs(p.sum(axis=2)-1)) > 1e-10:
            raise ValueError("Missing joint outcomes")
        hits = np.array([[rng.multinomial(n, a/sum(a)) for a in block] for block in p])
        colour = hits[:, :, 3:].sum(axis=2)/n
        missed = []
        for j, r in enumerate(targets):
            if max(abs(colour[:, j]-r["rate"])) > error+r["tolerance"]:
                missed.append(r["tick"])
        i = plan.PROBE_COUNTS.index(left["tick"])
        q = float((hits[1, i]-hits[0, i]) @ np.tile(np.arange(3), 2)/n)
        rows.append(dict(stop=stop, signed=signed, records=reports, hits=hits.tolist(),
                         colour=colour.tolist(), missed=missed, far=(q-4*error, q+4*error)))
    return dict(seed=plan.PROBE_SEED, trials=n, calibration=cal, predictions=targets,
                error=error, far_prediction=left, rows=rows)
