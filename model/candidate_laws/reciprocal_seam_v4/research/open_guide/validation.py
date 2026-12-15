"""Agreement of the four-receiver replay, the charged clock and the switch probes."""

from math import log, sqrt

import numpy as np

from . import predict, words


def distance(rows, baseline):
    return float(max(np.max(abs(np.subtract(a["hit"], b["hit"])))
                     for a, b in zip(rows, baseline, strict=True)))


def validate(forecast, *, controls=True):
    """The replay receives the setting and the stops. Only the scorer reads fitted values."""
    rng = np.random.default_rng(predict.SEED)
    trials = predict.TRIALS
    error = sqrt(log(2*3*14*len(forecast)/.01)/(2*trials))
    rows = []
    for f in predict.FIELDS:
        ledger, readings = words.replay(4, f, predict.STOPS, predict.STEPS)
        forecasts = [r for r in forecast if r["field"] == f]
        passed = 0
        residual = 0.
        observed = 0.
        hits = []
        for raw, expected in zip(readings, forecasts, strict=True):
            if expected["count"] != raw["count"]:
                raise ValueError("Unmatched clock records")
            counts = np.array([rng.multinomial(trials, [ledger["wrong"], ledger["occupied"],
                                                         h, m])
                               for h, m in zip(raw["hit"], raw["miss"], strict=True)])
            hits.append(counts.tolist())
            good = np.ones(14, dtype=bool)
            for key, obs in zip(("admitted", "hit", "miss"),
                                (counts[:, 2:].sum(axis=1), counts[:, 2], counts[:, 3]),
                                strict=True):
                diff = np.abs(obs/trials-expected[key])
                observed = max(observed, float(max(diff)))
                gap = np.max(np.abs(np.subtract(raw[key], expected[key])))
                residual = max(residual, float(gap))
                if gap > expected["limit"]:
                    raise ValueError("Prediction misses the physical replay")
                good &= diff <= expected["limit"]+error
            passed += int(sum(good))
        changed = {}
        if controls:
            for kw in (dict(graded=False), dict(twist=False), dict(flags=False),
                       dict(short=1), dict(short=2)):
                _, other = words.replay(4, f, predict.STOPS, predict.STEPS, **kw)
                key, value = next(iter(kw.items()))
                changed[f"{key}={value}"] = distance(other, readings)
        rows.append(dict(field=f, ledger=ledger, hits=hits, passed=passed, residual=residual,
                         observed=observed, controls=changed))
    return dict(trials=trials, seed=predict.SEED, error=error, rows=rows)
