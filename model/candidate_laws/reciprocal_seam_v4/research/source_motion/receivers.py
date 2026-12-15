"""Count both types of stocks after a localized launch and test the saved forecast."""

from math import log, sqrt

import numpy as np

from . import guide, motion, physical


def test_plan(predictions):
    n = motion.LOCAL_TRIALS
    rng = np.random.default_rng(motion.LOCAL_SEED)
    rates = 2*2*guide.SIZE*len(predictions)
    eps = sqrt(log(2*rates/.01)/(2*n))+1e-10
    rows = []
    for f in motion.FIELDS:
        for hand in (1, -1):
            plan = [r for r in predictions if r["field"] == f and r["hand"] == hand]
            p = physical.local(f, hand=hand)
            for r, v, t in zip(plan, p, motion.LOCAL, strict=True):
                if r["count"] != t:
                    raise ValueError("Wrong launch time")
                hits = rng.binomial(n, v)
                target = np.asarray(r["rates"])
                rows.append(dict(field=f, hand=hand, count=t, hits=hits.tolist(),
                                 difference=float(np.max(abs(hits/n-target))),
                                 limit=eps+r["error"],
                                 direct=float(np.max(abs(v-guide.position(f, t, hand=hand))))))
    return dict(seed=motion.LOCAL_SEED, trials=n, rates=rates, error=eps, rows=rows)


def removals():
    """Disable the tip source, occupied signs or double flag one at a time."""
    ordinary = guide.position(0, 5)
    results = {}
    for key, value in (("home", True), ("graded", False), ("flags", False)):
        changed = physical.local(0, stops=(5,), **{key: value})[0]
        results[key] = float(np.max(abs(ordinary-changed)))
    return results
