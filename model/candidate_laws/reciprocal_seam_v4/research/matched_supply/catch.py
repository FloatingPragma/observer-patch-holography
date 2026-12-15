"""Count the excess at each contact and meter the internal and connecting work separately."""

from math import log, sqrt

import numpy as np

from ...dynamics import PHASE_DENOMINATOR, RATE
from ..open_guide.balance import calibrate
from . import arrival, local_work
from .closed import Closed


def contrast(counts, n, sign):
    return sign*((counts[1]-counts[0]) @ np.arange(3))/n


def work(hits, n, weights):
    rates = (hits[:, :, 0]-hits[:, :, 1])/n
    result = (rates[1]-rates[0])*weights
    return np.r_[result[:6].reshape(3, 2).sum(axis=1), result[6:].sum()]


def read(k, side, f, calibration, n, comparisons):
    ends = []
    for g in calibration["gain"]:
        for q in calibration["colour"]["field"]:
            w = local_work.weights(side, (f, f), g, q)
            value = work(k, n, w)
            span = work_span(w)
            radius = np.sqrt(log(2*comparisons/.01)*span/n)+1e-8
            ends.extend([value-radius, value+radius])
    lo, hi = np.min(ends, axis=0), np.max(ends, axis=0)
    order = [2, 1, 0, 3] if side == 0 else [0, 1, 2, 3]
    return np.column_stack((lo, hi))[order]


def work_span(w):
    return np.r_[(w[:6]**2).reshape(3, 2).sum(axis=1), 4*sum(w[6:]**2)]


def detector(c, y, side):
    n = c.book.occupied[:, side*6:side*6+6].reshape(-1, 3, 2).sum(axis=2)
    if side == 0:
        n = n[:, ::-1]
    return np.array([np.bincount(column, weights=abs(y)**2, minlength=3) for column in n.T])


def bank(rng, n, p):
    return np.array([[rng.multinomial(n, v/sum(v)) for v in group] for group in p])


def controls(predicted):
    """Keep the original preparation. Change the release after the whole transfer."""
    out = []
    for r in predicted:
        if r["side"] != 0:
            continue
        f = r["field"]
        end = r["checks"][-1]
        _, inputs, _ = arrival.launch(f, False)
        row = dict(field=f, tick=end["tick"])
        for key, changed in (("unsigned", Closed(f, f, graded=False)),
                             ("paid_b", Closed(f, f, mask=0b101010))):
            rates = [detector(changed, changed.evolve(x, j, [end["tick"]])[0], 0)
                     for j, x in enumerate(inputs)]
            row[key] = contrast(np.array(rates), 1, 1).tolist()
        out.append(row)
    return out


def sample(predicted):
    rng = np.random.default_rng(arrival.TEST_SEED)
    n = arrival.WORK_TRIALS
    cal = calibrate(n, rng)
    stops = sum(len(r["checks"]) for r in predicted)
    eps = 2*sqrt(log(2*3*stops/.01)/n)+1e-8
    rows = []
    for r in predicted:
        f, side = r["field"], r["side"]
        c, inputs, _ = arrival.launch(f, False)
        ticks = [a["tick"] for a in r["checks"]]
        arms = [c.evolve(x, j, ticks) for j, x in enumerate(inputs)]
        checks = []
        for i, target in enumerate(r["checks"]):
            populations = np.array([detector(c, x[i], side) for x in arms])
            probes = np.array([local_work.instruments(c, x[i], side) for x in arms])
            observed = bank(rng, n, populations)
            recorded = bank(rng, n, probes)
            sign = 1-2*side
            change = contrast(observed, n, sign)
            exact = contrast(populations, 1, sign)
            bounds = read(recorded, side, f, cal, n, 4*stops)
            w = local_work.weights(side, (f, f), RATE, 9/PHASE_DENOMINATOR)
            direct = work(probes, 1, w)
            if side == 0:
                direct = direct[[2, 1, 0, 3]]
            expected = np.asarray(target["work"])
            if (max(abs(exact-target["occupancy"])) > target["tolerance"]
                    or max(abs(direct-expected)) > target["radius"]):
                raise ValueError("The propagated readings miss the forecast")
            passed = (np.all(abs(change-target["occupancy"]) <= target["tolerance"]+eps)
                      and np.all(expected+target["radius"] >= bounds[:, 0])
                      and np.all(expected-target["radius"] <= bounds[:, 1]))
            data = dict(tick=ticks[i], counts=observed.tolist(), signs=recorded.tolist(),
                        excess=change.tolist(), work=bounds.tolist(), passed=bool(passed))
            if i == 1:
                if change[2] <= eps or bounds[2, 0] <= 0:
                    raise ValueError("No resolved positive catch")
                data["price"] = (bounds[2, 0]/(change[2]+eps), bounds[2, 1]/(change[2]-eps))
            checks.append(data)
        rows.append(dict(field=f, side=side, checks=checks))
    return dict(seed=arrival.TEST_SEED, trials=n, calibration=cal, error=eps, rows=rows)
