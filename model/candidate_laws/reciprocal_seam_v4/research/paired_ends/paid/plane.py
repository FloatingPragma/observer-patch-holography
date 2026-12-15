"""Recover the rank of the quadratic recoil response without a supplied speed."""

import argparse
import json
from itertools import combinations
from math import acos, pi, sin, sqrt

import numpy as np

from .. import guide
from . import detector as d, read, source, spatial

PAIRS = tuple(combinations(range(3), 2))
SINGLE = np.eye(3, dtype=int)
SETTINGS = [*SINGLE, *(SINGLE[i]+SINGLE[j] for i, j in PAIRS)]
HELD = np.array([1, 1, -1])
SEPARATING = np.array([1, -1, 1])


def controls(word, folded):
    a, b, c = word
    return np.array([.5*(a+b), .5*(a+b), c]) if folded else np.asarray(word)


def release(n, side, word, folded):
    """Swap the rest stock to the selected block. The other block is untouched in flight."""
    wait = 2**n
    h = guide.matrix(n)
    k = pi/(4*wait)*controls(word, folded)
    at_k = spatial.spatial(n, k, spatial.SLOPE)
    sea = np.linalg.eigh(h)[1][:, :2*n]
    eig, vec = np.linalg.eigh(at_k)
    u = spatial.ports(n, side)[0]
    # Pull the measured input port back through the complete moving propagator.
    back = (np.exp(1j*wait*np.outer([1, 2], eig))*(u @ vec.conj())) @ vec.T
    blank = np.sum(abs(back @ sea.conj())**2, axis=1)
    change = side*abs(back @ u)**2
    other = vec[:, :2*n] @ vec[:, :2*n].conj().T
    # The swap acts on the full blocks. Each is initially in its own filled band.
    delta = at_k-h
    bill = np.trace(delta @ (sea @ sea.conj().T-other)).real
    return np.stack((blank, blank+change), axis=1), [bill, bill+side*(u @ delta @ u).real]


def responses(direct, side, wait):
    """Read squared displacement and rest phase intervals from two direct stops."""
    p, e = read.frequency(direct)
    if p.shape != (2, 2) or side not in (-1, 1):
        raise ValueError("Incomplete signed response")
    a, b = 1-side*(p[:, 1]-p[:, 0])
    da, db = e.sum(axis=1)
    if a <= da or b <= db or b+db >= 4*(a-da):
        raise read.Unresolved("No direct branch")
    lo, hi = [acos(sqrt((b-j*db)/(4*(a+j*da)))) for j in (-1, 1)]
    ylo = (a-da)*(lo/sin(lo))**2
    yhi = (a+da)*(hi/sin(hi))**2
    if lo**2 <= yhi:
        raise read.Unresolved("Unresolved rest response")
    q = pi/(4*wait)
    return ((ylo, yhi/(1-q*q/3)), (sqrt(lo**2-yhi), sqrt(hi**2-ylo)))


def polarize(intervals):
    """Interval polarization for three singles and their three pair sums."""
    if len(intervals) != 6:
        raise ValueError("Six squared responses required")
    values = np.asarray(intervals)
    centre, width = values.mean(axis=1), np.ptp(values, axis=1)/2
    g, err = np.diag(centre[:3]), np.diag(width[:3])
    for m, (i, j) in enumerate(PAIRS, start=3):
        g[i, j] = g[j, i] = (centre[m]-centre[i]-centre[j])/2
        err[i, j] = err[j, i] = (width[m]+width[i]+width[j])/2
    return g, err


def infer(records):
    """Only bank counts, sign and matched duration. The construction label stays out."""
    s, wait = records["side"], 2**records["n"]

    def readout(trials):
        return responses(trials, s, wait)

    signals = list(map(readout, records["six"]))
    gram, widths = polarize([sq for sq, _ in signals])
    eig = np.linalg.eigvalsh(gram)
    radius = np.linalg.norm(widths)
    if eig[0] < -radius:
        raise read.Unresolved("No positive metric compatible with the intervals")
    rest = [read.supply(records["supply"]), *(x for _, x in signals)]
    volume = [sqrt(np.prod(np.maximum(eig+j*radius, 0))) for j in (-1, 1)]
    results = {}
    for key, word in (("held", HELD), ("broken", HELD), ("separating", SEPARATING)):
        middle = word @ gram @ word
        err = abs(word) @ widths @ abs(word)
        predicted = [middle-err, middle+err]
        measured, price = readout(records[key])
        results[key] = dict(predicted=predicted, squared=measured,
                            match=read.intersects(predicted, measured),
                            common_price=read.intersects(*rest, price))
    return dict(n=records["n"], side=s, gram=gram, widths=widths, eigenvalues=eig,
                radius=radius, required=int(sum(eig > radius)),
                common_phase=[max(a for a, _ in rest), min(b for _, b in rest)],
                response_volume=volume, **results)


def replay():
    rng = np.random.default_rng(4077605818)
    reports, counts = [], []

    def sample(rates):
        rates = np.asarray(rates)
        if not np.all((rates >= -1e-10) & (rates <= 1+1e-10)):
            raise ValueError("Invalid detector probability")
        return np.stack((np.full(rates.shape, d.TRIALS, dtype=np.int64),
                         rng.binomial(d.TRIALS, np.clip(rates, 0, 1))), axis=-1)

    for n in (8, 16):
        for side in (1, -1):
            for folded in (False, True):
                bills = []

                def trial(word):
                    rates, cost = release(n, side, word, folded)
                    bills.append(cost)
                    return sample(rates)

                # Miss the sign-reversed C pulse in the changed controller.
                row = dict(n=n, side=side, six=list(map(trial, SETTINGS)),
                           held=trial(HELD), broken=trial([1, 1, 0]),
                           supply=sample(source.neutral_rate(n)))
                counts.append(dict(folded=folded, bills=bills, **row))
    # Keep the original draw order. A+B-C is in the common plane of the
    # two laws. A-B+C tests their distinct forecasts on fresh releases.
    for row in counts:
        rates, cost = release(row["n"], row["side"], SEPARATING, row["folded"])
        row["bills"].append(cost)
        row["separating"] = sample(rates)
        records = {k: v for k, v in row.items() if k not in ("folded", "bills")}
        reports.append(dict(folded=row["folded"], **infer(records)))
    return reports, counts


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--raw", action="store_true")
    args = parser.parse_args()
    reports, data = replay()
    print(json.dumps(dict(summary=reports, records=data) if args.raw else reports,
                     default=lambda x: x.tolist(), indent=2))
