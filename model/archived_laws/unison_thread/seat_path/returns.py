"""Look for a residual preference against the previous close's home."""

import json
from math import log

import numpy as np
from scipy.optimize import brentq

from . import endpoints as e

SPLIT = 32
LIMIT = log(20000)
FIELDS = ("joint", "additive", "directionless", "observed_order")


def backward(words, slots, home, q):
    """Read back to the previous close. Like contacts erase individual identity."""
    idx = 2
    while idx >= 0:
        peer = int(slots[home, idx])
        (slot,) = np.flatnonzero(slots[peer] == home)
        a, b, x, y = (int(words[home, idx]) // d % 3 for d in (27, 9, 3, 1))
        if x != 1 + q or words[peer, slot] != 27 * b + 9 * a + 3 * y + x:
            raise ValueError("inconsistent arrival")
        if y == x:
            return None
        if y != 1 or sorted((a, b)) != sorted((x, y)):
            raise ValueError("unmatched charge")
        if a == x:
            idx -= 1
        else:
            home = peer
            idx = slot - 1
    return home


def weight_index(reading):
    order = tuple(np.argsort(-reading))
    if len(set(reading)) != 3 or (reading == 0.5).any():
        raise ValueError("priority tie")
    return 4 * e.ORDERS.index(order) + int(sum(reading > 0.5))


def opportunities(data, closing):
    ranks = {
        name: e.weights(m) for name, m in zip(FIELDS[:2], data.signed, strict=True)
    }
    ranks["directionless"] = e.weights(np.zeros_like(data.signed[0]))
    reached = {}
    counts = dict(initial=0, ambiguous=0, same=0, different=0)
    selected = []
    for i, k, a, q, peers, neutral in e.trials(data):
        # A recovered previous endpoint, eligibility and all predictions
        # use only reports through k (zero-based).
        forecast = None
        if k == 0:
            counts["initial"] += 1
        else:
            source = backward(data.words[k], data.slots[k], a, q)
            if source is None:
                counts["ambiguous"] += 1
            elif source == a:
                counts["same"] += 1
            else:
                counts["different"] += 1
                prior = reached.get((k, a))
                if prior is not None and prior != (source, q):
                    raise ValueError("previous endpoint mismatch")
                support, P = e.gates(a, peers, neutral)
                channel = (
                    P[:, support.index(source)] if source in support else np.zeros(24)
                )
                forecast = {
                    model: float(weight[i] @ channel) for model, weight in ranks.items()
                }
                forecast["observed_order"] = float(channel[weight_index(closing[i])])
        path = e.trace(data.words[k + 1], data.slots[k + 1], a, q, neutral)
        end = path[-1]
        if end != e.CENSORED:
            if (k + 1, end) in reached:
                raise ValueError("two exclusive paths reach the same location")
            reached[k + 1, end] = (a, q)
        if forecast is not None:
            if end == source and min(forecast.values()) <= 0:
                raise ValueError("return outside support")
            selected.append(
                dict(
                    close=k + 1,
                    origin=source,
                    launch=a,
                    sign=q,
                    strict=prior is not None,
                    end=end,
                    prob=forecast,
                )
            )
    return counts, selected


def estimate(p, y):
    if not np.any(p):
        return 1.0

    def slope(w):
        return y.sum() - np.sum(w * p / (1 + (w - 1) * p))

    if slope(1.0) >= 0:
        return 1.0
    if slope(1 / 8) <= 0:
        return 1 / 8
    return float(brentq(slope, 1 / 8, 1.0))


def gain(p, y, w):
    return float(y.sum() * log(w) - np.log1p((w - 1) * p).sum())


def table(rows):
    fit = np.array([r["close"] <= SPLIT for r in rows], dtype=bool)
    event = np.array([r["end"] == r["origin"] for r in rows], dtype=bool)

    def counts(use):
        part = [r for r, flag in zip(rows, use, strict=True) if flag]
        return dict(
            trials=len(part),
            returned=int(event[use].sum()),
            double=sum(r["sign"] > 0 for r in part),
            censored=sum(r["end"] == e.CENSORED for r in part),
        )

    out = dict(train=counts(fit), held=counts(~fit))
    for name in FIELDS:
        all_p = np.asarray([r["prob"][name] for r in rows])
        if np.any(all_p < 0) or np.any(all_p >= 1):
            raise ValueError("invalid probability")
        train = estimate(all_p[fit], event[fit])
        best = estimate(all_p, event)
        p, y = all_p[~fit], event[~fit]
        out[name] = dict(
            all_factor=best,
            all_gain=gain(all_p, event, best),
            train_factor=train,
            held_zero=int((p == 0).sum()),
            held_expected=float(p.sum()),
            held_gain=gain(p, y, train),
            held_half=gain(p, y, 0.5),
            held_half_cost=-gain(p, p, 0.5),
        )
    return out


def report():
    out = {}
    with np.load(e.stay.PACKET, allow_pickle=False) as saved:
        for key, data in e.archives():
            counts, rows = opportunities(data, saved[key + "_closing"])
            out[key] = dict(
                selection=counts,
                primary=table(rows),
                strict=table([r for r in rows if r["strict"]]),
            )
    return out


if __name__ == "__main__":
    print(json.dumps(report(), indent=2, allow_nan=False))
