"""Predict the two local miss histories using only the centre and plus inverse counts."""

import json
from math import log
from pathlib import Path

import numpy as np

from . import material_rate as m

SOURCE = m.OUT.parents[1] / "row_26/untagged.json"
OUT = Path(__file__).with_suffix(".json")
LOG = log(2 * 512 / 1e-6)
ROUTES = ["centre", "plus"]


def scores(seat):
    """One score per inverse and pair, for each HY appointment."""
    q = m.survival(seat).reshape(-1, 2, 3)
    a = q.mean(axis=(1, 2))
    g = (4 * q - 2 * q[:, ::-1] - 2 * a[:, None, None]) / 3
    return a, np.concatenate((g, -g.sum(axis=2, keepdims=True)), axis=2)


def predict(score, counts, size):
    a, g = score
    f = np.asarray(counts) / size
    assert f.shape == (2, 2, 4) and np.all(f >= 0) and np.all(f.sum(axis=-1) == 1)
    rates = a + np.einsum("nib,sib->sn", g, f)
    return rates, (np.ptp(g, axis=2) ** 2).sum(axis=1) / size


def contrast(rates):
    stops = np.array(m.STOPS)
    return rates[0, stops] - rates[1, stops + 1]


def band(v):
    return np.sqrt(LOG * v / 2)


def report():
    src = json.loads(SOURCE.read_bytes())
    assert src["routes"] == src["inverses"][:2] == ROUTES
    assert src["seats"] == [1600534000 + h for h in m.probe.HOMES[:8]]
    for key in ROUTES:
        assert tuple(src["words"][key]) == m.probe.radii.BALANCED[key]
    size = src["offers_per_bank"]
    sharp = {
        (r["mode"], r["sign"]): r["sharp"][:2]
        for r in src["cases"]
        if r["mode"] in ("load", "transfer")
    }
    # Freeze every forecast before reading the held counts.
    forecasts = {}
    for observer, seat in (("H", 8), ("Y", 9)):
        score = scores(seat)
        for mode in ("load", "transfer"):
            counts = [sharp[mode, sign] for sign in (1, -1)]
            forecasts[observer, mode] = predict(score, counts, size)

    held = json.loads(m.OUT.read_bytes())
    ids = {k: src[k] for k in ("manifest", "extract")}
    assert all(held[k] == v for k, v in ids.items())
    assert tuple(held["homes"]) == m.probe.HOMES and tuple(held["stops"]) == m.STOPS
    total = held["completed_per_sign"]
    rows = []
    n = np.array(m.STOPS)
    for r in held["banks"]:
        key = r["observer"], r["change"]
        pred, v = forecasts.pop(key)
        observed = np.array([r[s + "_survivors"] for s in ("plus", "minus")]) / total
        assert observed.shape == pred.shape and np.all(observed[:, 0] == 1)
        diff = abs(pred - observed)
        joint = band(v + 1 / total)
        delta = v[n] + v[n + 1]
        assert np.all(diff <= joint)
        assert np.all(
            abs(contrast(pred) - contrast(observed)) <= band(delta + 2 / total)
        )
        rows.append(
            {
                "observer": key[0],
                "change": key[1],
                "max_error": round(float(diff.max()), 10),
                "max_joint_band": round(float(joint.max()), 10),
                "predicted": contrast(pred).round(10).tolist(),
                "held": contrast(observed).round(10).tolist(),
                "forecast_band": band(delta).round(10).tolist(),
                "joint_band": band(delta + 2 / total).round(10).tolist(),
            }
        )
    assert not forecasts
    return {
        **ids,
        "offers_per_inverse": size,
        "offers_per_held_bank": total,
        "appointments": m.DEADLINE,
        "stops": list(m.STOPS),
        "rows": rows,
    }


if __name__ == "__main__":
    print(json.dumps(report(), indent=2))
