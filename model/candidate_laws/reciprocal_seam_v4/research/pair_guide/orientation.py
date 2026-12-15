"""Forecast a two-source comparison from three local sign banks on one output."""

from math import log, sqrt

import numpy as np

from ..open_guide.spin_plan import inputs
from . import plan, source

SEED = 1229
TEST_SEED = 1231


def forecast():
    a, b, preparation = inputs()
    # Only the frame and projection are used. The production rate is measured here.
    preparation.pop("paid")
    weight = abs(b @ a.conj())**2
    count = 3*2*len(plan.LOADS)
    eps = sqrt(log(2*count/.01)/(2*plan.TRIALS))+1e-8
    rng = np.random.default_rng(SEED)
    pair = source.Pair()
    rows = []
    for n in plan.LOADS:
        _, y = pair.launch(n)
        y /= np.linalg.norm(y)
        for side, (modes, z) in enumerate(zip(pair.modes, (y, y.T), strict=True)):
            x, t = [m.T @ z for m in modes]
            p = [np.linalg.norm(x)**2, np.linalg.norm(x+t)**2/2, np.linalg.norm(x+1j*t)**2/2]
            k = rng.binomial(plan.TRIALS, p)
            r = np.linalg.norm(2*k/plan.TRIALS-1)
            d = 2*sqrt(3)*eps
            purity = ((1+max(0., r-d)**2)/2, (1+min(1., r+d)**2)/2)
            if purity[0] > purity[1]:
                raise ValueError("Unphysical sign data")
            lo, hi = [(1-v*weight)/2 for v in reversed(purity)]
            rows.append(dict(load=n, side=side, signs=k.tolist(), purity=purity,
                             predictions=np.column_stack((lo, hi)).tolist()))
    return dict(seed=SEED, trials=plan.TRIALS, preparation=preparation, error=eps, rows=rows)
