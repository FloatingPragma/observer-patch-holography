"""Count both the reference and the added lower through the same complete impulse."""

from math import log, sqrt

import numpy as np
from scipy.linalg import eigh

from ..charged_words.words import N, group
from . import contact, impulse, supply


def detections(outputs, spin):
    """Compress each reader to the occupied columns, including every reference mode."""
    a, b = np.split(outputs, 2)
    if spin:
        w = group()
        x = w.left(w.first)
        flag = .5*np.eye(N)+.25j*(x-x.T)
        return b.conj().T @ b, b.conj().T @ flag @ b
    return (b.conj().T @ b, (a+b).conj().T @ (a+b)/2,
            (a+1j*b).conj().T @ (a+1j*b)/2)


def banks(v, p, stops, spin, rng, trials):
    """The kick translates one momentum block to p. Undo before the read."""
    h = contact.release(p)
    e, u = eigh(h)
    # The second rail at the incident zero pattern fills exactly even after a finite ramp.
    start = np.column_stack([np.eye(2*N)[:, N:], np.r_[v, 0*v]])
    if np.linalg.norm(start.conj().T @ start-np.eye(N+1)) > 1e-10:
        raise ValueError("The added seat is not vacant")
    rows = []
    for t in stops:
        y = u @ (np.exp(-1j*e*t)[:, None]*(u.conj().T @ start))
        readers = []
        for f in detections(y, spin):
            counts, means = [], []
            for matrix in (f[:-1, :-1], f):
                r = np.linalg.eigvalsh(matrix)
                if min(r) < -1e-10 or max(r) > 1+1e-10:
                    raise ValueError("An occupied count has no probability law")
                means.append(float(sum(r)))
                counts.append(int(sum(rng.binomial(trials, np.clip(r, 0., 1.)))))
            readers.append(dict(means=means, counts=counts, difference=(counts[1]-counts[0])/trials))
        rows.append(readers)
    return rows


def sample(charge, trials=2_000_000, seed=709, risk=.01):
    if not isinstance(trials, int) or trials < 1 or not 0 < risk < 1:
        raise ValueError("Invalid trial plan")
    rng = np.random.default_rng(seed)
    v, _ = supply.experiment(charge["range"], charge["count"])
    # The two count laws use N and N+1 Bernoulli factors. Include source leakage.
    error = sqrt((2*N+1)*log(2*34/risk)/(2*trials))+.00005
    rows, freq = [], []
    for p in impulse.PITCHES:
        r = banks(v, p, (2, *impulse.TIMES), False, rng, trials)
        freq.append(impulse.energy([[z["difference"] for z in row] for row in r], error))
        rows.append(r)
    model = impulse.fit(*freq)
    forecast = impulse.predict(model)
    held = []
    for hand, name in ((1, "forward"), (-1, "reverse")):
        p = tuple(hand*x for x in impulse.HOLD)
        r, = banks(v, p, [impulse.STOP], True, rng, trials)
        for key, row in zip(("transfer", name), r, strict=True):
            lo, hi = forecast[key]
            if not lo-error <= row["difference"] <= hi+error:
                raise ValueError("Occupied replay contradicted the two impulse fit")
        held.append(r)
    return dict(trials=trials, seed=seed, risk=risk, error=error, inputs=rows,
                model=model, energies=freq, forecast=forecast, held=held)
