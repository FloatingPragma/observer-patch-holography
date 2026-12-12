"""An independent change of the reference while retaining the same open detector."""

from fractions import Fraction
from functools import cache
import json

import numpy as np
from scipy.linalg import expm

from . import frame_escape as op, frame_sharp as sharp

# External comparisons only. Neither simulation nor inversion uses these inputs.
# NIST CODATA 2022, allascii.txt, kilograms.
ELECTRON = Fraction("9.1093837139e-31")
PLANCK = Fraction("2.176434e-8")


@cache
def prepared():
    """Empty d2 and d3 at every store, by swapping with existing vacancies."""
    stock, flux = op.blank()
    w, f = stock.copy(), flux.copy()
    holders = [j for _, _, d in op.arms.copies() for j in d[1:]]
    busy = set(sum(op.arms.support(), ())+op.exits()) | {3010, 3972, 3975, 1544}
    available = sorted(i for i in stock.keys()-busy if stock[i] == 0)
    target = available[:len(holders)]
    for i, j in zip(holders, target, strict=True):
        if (w[i], w[j]) != (4, 0):
            raise ValueError("Invalid neutral booking")
        for a, b in op.arms.source.transpose(op.arms.route(f, i, j)):
            op.arms.book(w, f, a, b)
    if f != flux or w != {**stock, **dict.fromkeys(holders, 0), **dict.fromkeys(target, 4)}:
        raise ValueError("Clearing the stores left another change")
    return w, f, target


def records(k, length):
    """Check the field cost of both directions of the loading route."""
    if length not in (1, 2, 3):
        raise ValueError("Unknown store")
    p, _, d = op.arms.copies()[k]
    stock, flux, _ = prepared()
    w, f = stock.copy(), flux.copy()
    route = (p[0],)+d[:length]
    links = list(zip(route, route[1:]))
    for edge in links[1:]:
        op.arms.book(w, f, *edge)
    parked = w.copy(), f.copy()
    start = sum(t*t for t in f.values())
    costs = []
    for edge in reversed(links):
        op.arms.book(w, f, *edge)
        costs.append(sum(t*t for t in f.values())-start)
    if (w[p[0]] != 5 or any(w[j] for j in d) or any(w[j] for j in p[1:])
            or any(f[min(i, j), max(i, j)] for i, j in links)):
        raise ValueError("A different excitation reached the entrance")
    for edge in links:
        op.arms.book(w, f, *edge)
    if parked != (w, f):
        raise ValueError("Failed to restore the complete store")
    return tuple(costs)


def beat(k, length):
    """Early vs late loading at fixed length, with common exit monitoring."""
    change = records(k, length)[-1]
    h = op.hamiltonian(k)+(change-op.field(k)[0])*np.eye(10)/36
    no_click = expm(-2j*h)[:9, :9]
    v = np.r_[np.linalg.matrix_power(no_click, op.CHECKS)[:, 0], 0j]
    # The two ramps pay equal cost. Only the entrance component can interfere
    # after the final holds. It pays the entrance bill instead of parking.
    cue = np.exp(-1j*change*length/108)
    z = np.array([cue*(expm((-1j*int(n)/3)*h)@v)[0] for n in sharp.DELAYS])
    xy = np.column_stack((z.real, z.imag))
    p = float(np.vdot(v, v).real)
    return np.stack(((1+p)/4+xy/2, (1+p)/4-xy/2, np.full_like(xy, (1-p)/2)), axis=-1)


def comparison(interval):
    """Test the additional interpretation of the whole phase as a rest phase."""
    return dict(target_phase=float(ELECTRON/PLANCK),
                mass_kg=[float(PLANCK)*x for x in interval],
                ratio=[float(PLANCK/ELECTRON)*x for x in interval])


def readout():
    rng = np.random.default_rng(2026120115)
    results = []
    for k in range(op.arms.SIZE):
        for length in (1, 2, 3):
            np.testing.assert_array_equal(records(k, length), -9*np.arange(1, length+1))
    for length in (1, 2, 3):
        data = rng.multinomial(sharp.TRIALS, beat(0, length))
        rate = sharp.frequency(data)
        cost = records(0, length)[-1]
        results.append(dict(length=length, scores=data.tolist(), phase=rate,
                            corrected_phase=[v-cost/108 for v in rate]))
    return dict(seed=2026120115, remote=prepared()[2], readings=results,
                direct_clock=comparison(results[0]["phase"]))


if __name__ == "__main__":
    print(json.dumps(readout(), allow_nan=False))
