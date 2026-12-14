"""Joint creation, independent control of additivity, and all refused channels."""

from math import log, sqrt

import numpy as np

from ...dynamics import RATE
from . import predict, source


def replay(row, **settings):
    links = row["links"]
    x = source.evolve(row["range"], row["count"], links, row["ends"], (1, 1), **settings)
    i, = source.channels(links)
    ids = [0]+[source.words().index((i, *arm)) for arm in source.ARMS]
    if abs(np.linalg.norm(x)-1) > 1e-10:
        raise ValueError("Invalid source evolution")
    return abs(x[ids])**2, float(sum(abs(x[j])**2 for j in range(len(x)) if j not in ids))


def sample(predictions):
    n = predict.TEST_TRIALS
    rng = np.random.default_rng(predict.TEST_SEED)
    eps = sqrt(log(2*6*len(predictions)/.01)/(2*n))+1e-10
    rows = []
    for plan in predictions:
        p, leak = replay(plan)
        drift, _ = replay(plan, drift=RATE)
        k = rng.multinomial(n, np.r_[p, leak])
        limit = eps+plan["error"]
        target = np.asarray(plan["rates"])
        rows.append(dict(hits=k.tolist(), leakage=leak, limit=limit,
                         discrepancy=float(np.max(abs(k[:5]/n-target))),
                         control=float(np.max(abs(drift-target)))))
    return dict(trials=n, seed=predict.TEST_SEED, error=eps, rows=rows)
