"""Adapt the signed blank-contact calibration to the actual emitted detector."""

from math import log, sqrt

import numpy as np
from scipy.linalg import expm

from ..balanced_tip.contact import Tip
from ..balanced_tip.echo import exposure
from . import balance, source

TRIALS = 2**30
SEED = 1237


class Reversed(source.Arm):
    """Bias the near tip directly instead of through the balanced branch."""

    def tip_records(self, tail, biases, sites):
        devices, raw = super().tip_records(tail, biases, sites)
        tip = Tip(self.book.occupied[:, 1], 0, -3, 1)
        devices[0] = tip
        raw[:, 0] = tip.bits*tip.delta.sum()
        return devices, raw


def calibrate(device, rng, eps, gain):
    b = device.book
    h = exposure(device, 0, 0).toarray()
    u = expm(-1j*h)[:, b.labels[13]]
    x, y = u[b.labels[[13, 14]]]
    if abs(abs(x)**2+abs(y)**2-1) > 1e-10:
        raise ValueError("Isolated contact leaked")
    p, odd = abs(y)**2, abs(x-y)**2/2
    k = rng.binomial(TRIALS, (p, odd))
    hit, o = k/TRIALS
    written = balance.ratio(balance.ranges(1-2*o, 2*eps), balance.ranges(hit, eps))
    values = [g*z for g in gain for z in written]
    return dict(counts=k.tolist(), price=(min(values), max(values)))


def sample(report):
    cal = report["calibration"]
    eps = sqrt(log(2*6/.01)/(2*TRIALS))+1e-8
    rng = np.random.default_rng(SEED)
    sensors = [calibrate(b, rng, eps, cal["gain"]) for _, b in source.Pair().arms]
    opposite = calibrate(Reversed(1, (0, 0, 0)), rng, eps, cal["gain"])
    rows = []
    for r in report["rows"]:
        arms = []
        for sensor, arm in zip(sensors, r["arms"], strict=True):
            # Replace only the charged tip calibration. The battery uses its own unit.
            scale = dict(cal, unit=[v/9 for v in sensor["price"]])
            arms.append(balance.work(np.array(arm["meters"]), report["error"], scale))
        fee = balance.read(report["trials"]-r["counts"][0], r["sign"], arms, cal,
                           report["error"], r["load"])
        rows.append(dict(load=r["load"], even=r["even"], arms=arms, fee=fee))
    return dict(seed=SEED, trials=TRIALS, error=eps, sensors=sensors, opposite=opposite, rows=rows)
