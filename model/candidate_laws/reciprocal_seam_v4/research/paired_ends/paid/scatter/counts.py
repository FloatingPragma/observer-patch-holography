"""Generate independent count tables for work, the two pitch readers and the contact."""

from functools import lru_cache

import numpy as np

from .....openwave.row_23 import flow_vertex as flow
from .. import detector
from . import collision as c


@lru_cache(maxsize=1)
def calibrate():
    """Exchange reconstructed from the registered Level 4 bypasses."""
    report = flow.report()
    if report["manifest_sha256"] != "c2a013ac6c3938ee4dbab0f85574ebc0a70fc56f27e40c41aec6dae0c574fae6":
        raise ValueError("Unrecognized calibration")
    return {name: (panel["reading"]["exchange"], panel["reading"]["electric"][0])
            for name, panel in report["panels"].items()}


def sample(rng, trial):
    w, tap, clock = trial
    total = detector.TRIALS
    if np.max(abs(1-w.sum(axis=1))) > 1e-10:
        raise ValueError("Lost probability")
    return dict(charge=np.stack([rng.multinomial(total, p/p.sum()) for p in w]),
                colour=np.stack([rng.multinomial(total, p/p.sum()) for p in w]),
                tap=rng.binomial(total, tap), clock=rng.binomial(total, clock))


def draw(rng, n, control):
    g, k = calibrate()["transport" if control == "reduced" else "native"]
    rows = [sample(rng, c.experiment(n, pitch, control)) for pitch in c.PITCHES]
    return dict(n=n, calibration=(0., 0.) if control == "bypass" else (g, 4e-7),
                electric=(k, 4e-7), rows=rows)
