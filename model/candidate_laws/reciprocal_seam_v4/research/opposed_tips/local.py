"""One occupied array. A local electric intervention at the next receiver."""

from math import log, sqrt

import numpy as np
from scipy.linalg import eigh

from ...dynamics import Sector
from . import prediction, push, sweep

S = sweep.SIZE*sweep.N


def occupation(v, projector):
    overlap = projector.conj().T @ v
    probabilities = abs(overlap)**2
    return np.stack((probabilities[:, :S].sum(axis=1), probabilities.sum(axis=1)))


def phase(e, u, v, t):
    return u @ (np.exp(-1j*e*t)[:, None]*(u.conj().T @ v))


def audit(f, load=True):
    """Evolve all 360 filled columns and both possible extra spin flags together."""
    h = sweep.sites(f, 0.)
    field = Sector([(0, 1)], {0: 5, 1: 0}, [0])
    d = field.electric[1]-field.electric[0] if load else 0.
    target = np.tile(np.repeat(np.eye(sweep.SIZE)[prediction.TARGET], sweep.N), 2)
    active = h+d*np.diag(target)
    e, u = eigh(h)
    a, b = eigh(active)
    probes = [np.kron(np.eye(2*sweep.SIZE), push.spin(f, hand)[0][:, None])
              for hand in prediction.HANDS]
    cols = np.column_stack((np.eye(2*S)[:, S:], *(x[:, 0] for x in probes)))
    x = phase(e, u, cols, prediction.FREE)
    y = phase(a, b, x, prediction.ON)
    supplied = d*np.linalg.norm(target[:, None]*x, axis=0)**2
    returned = d*np.linalg.norm(target[:, None]*y, axis=0)**2
    delta = (np.sum(y.conj()*(h @ y), axis=0)-np.sum(cols.conj()*(h @ cols), axis=0)).real
    drift = np.max(abs(delta-supplied+returned))
    if drift > 1e-9:
        raise ValueError("A local switch was omitted")
    rows = []
    for i, hand in enumerate(prediction.HANDS):
        plus = S+i
        rows.append(dict(field=f, hand=hand, records=[],
                         on=[float(sum(supplied[:S])), float(supplied[plus])],
                         off=[float(sum(returned[:S])), float(returned[plus])], drift=float(drift)))
    for t in prediction.AFTER:
        z = phase(e, u, y, t)
        for i, row in enumerate(rows):
            all_inputs = np.column_stack((z[:, :S], z[:, S+i]))
            rates = occupation(all_inputs, probes[i])
            direct = np.linalg.norm(z[:, S+i].reshape(6, sweep.N), axis=1)**2
            excess = rates[1]-rates[0]
            outside = float(np.max(abs(direct-excess)))
            if np.min(rates) < -1e-10 or np.max(rates) > 1+1e-10 or outside > 1e-8:
                raise ValueError("The spin and outward cut reports disagree")
            row["records"].append(dict(wait=t, rates=np.clip(rates, 0., 1.).tolist(),
                                       excess=excess.tolist(), outside=outside))
    return rows


def sample(forecast, trials=2_000_000, seed=823, risk=.01):
    if not isinstance(trials, int) or trials < 1 or not 0 < risk < 1:
        raise ValueError("Invalid trial plan")
    rng = np.random.default_rng(seed)
    rates = len(push.FIELDS)*len(prediction.HANDS)*len(prediction.AFTER)*12
    error = sqrt(log(2*rates/risk)/(2*trials))+1e-8
    rows = [r for f in push.FIELDS for r in audit(f)]
    for row, target in zip(rows, forecast, strict=True):
        if any(row[k] != target[k] for k in ("hand", "field")):
            raise ValueError("Wrong launch")
        for r, goal in zip(row["records"], target["records"], strict=True):
            if r["wait"] != goal["wait"]:
                raise ValueError("Wrong waiting time")
            k = rng.binomial(trials, r["rates"])
            delta = float(np.max(abs(k/trials-goal["rates"])))
            if delta > error+goal["error"]:
                raise ValueError("A local detector failed its forecast")
            r.update(hits=k.tolist(), deviation=delta)
    return dict(trials=trials, seed=seed, rates=rates, error=error, risk=risk, rows=rows)
