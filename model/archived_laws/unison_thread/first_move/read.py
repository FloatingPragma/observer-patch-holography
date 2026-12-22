"""Test each actual first transfer against the previously measured fields."""

import json
from math import log

import numpy as np
from scipy.optimize import brentq

from ..compass import archive
from ..ranging import packet
from . import settings

LIMIT = log(400)
PROB = np.array([0.5, 0.25, 0.125, 0.125])
RIVALS = dict(
    reverse=PROB[[2, 1, 0, 3]],
    even=(PROB + PROB[[2, 1, 0, 3]]) / 2,
    uniform=np.array([7 / 24] * 3 + [1 / 8]),
)


def forecasts(data, neighbors):
    t, h, q = data["rows"].T
    peer = neighbors[h]
    signed = data["closing"] * q[:, None]
    order = np.argsort(-signed, axis=1)
    targets = np.take_along_axis(peer, order, axis=1)
    cost = np.take_along_axis(data["source"], order, axis=1)
    rank = np.lexsort((targets, -cost), axis=1)
    return targets, rank[:, 0], rank[:, 2]


def outcomes(data, targets, contacts):
    """The first move has one winner or a complete three-contact miss."""
    words, peers, first, address = contacts
    t, h, q = data["rows"].T
    np.testing.assert_array_equal(peers[t, h], targets)
    code = words[t, h].astype(int)
    pre = code // 27
    peer = code // 9 % 3
    post = code // 3 % 3
    moved = pre != post

    def earliest(hit):
        return np.where(hit.any(axis=1), hit.argmax(axis=1), 3)

    ans = earliest(moved)
    before = np.arange(3) <= ans[:, None]
    if np.any(before & ((pre != q[:, None] + 1) | (peer != 1))):
        raise ValueError("foreign arrival before a decision")
    edge = address[h[:, None], targets]
    lo_wins = first[t[:, None], edge]
    transferable = ((h[:, None] > targets) == lo_wins) == (q[:, None] > 0)
    np.testing.assert_array_equal(ans, earliest(transferable))
    # Read each destination's own comparison, not its final load.
    sent = np.flatnonzero(ans != 3)
    j = targets[sent, ans[sent]]
    slot = (peers[t[sent], j] == h[sent, None]).argmax(1)
    other = words[t[sent], j, slot]
    if not np.all((other // 27 == 1) & (other // 3 % 3 == 1 + q[sent])):
        raise ValueError("no receipt")
    return ans


def read(key):
    info, _ = archive.inputs(key)
    data = settings.load(key)
    neighbors = np.asarray(info["neighbors"])
    targets, high, low = forecasts(data, neighbors)
    contacts = packet.read(key)
    loads = contacts[0][settings.FIRST - 1 : -1, :, -1].astype(int) // 3 % 3
    np.testing.assert_array_equal(
        np.asarray(list(settings.select(info, loads))), data["rows"]
    )
    actual = outcomes(data, targets, contacts)
    t, h, q = data["rows"].T
    return np.c_[t, h, q, actual, high, low], targets, data


def tilt(p, high):
    """Compare any given additional log odds to zero, including adaptive stops."""

    def gain(delta):
        return float(np.logaddexp(np.log1p(-p), np.log(p) + delta).sum() - high * delta)

    def end(direction):
        if (direction < 0 and high == 0) or (direction > 0 and high == len(p)):
            return None
        x = direction
        while gain(x) < LIMIT:
            x *= 2
        return float(brentq(lambda d: gain(d) - LIMIT, min(0, x), max(0, x)))

    return [end(-1), end(1)]


def measure(rows):
    t, h, q, ans, hi, lo = rows.T
    counts = np.bincount(ans, minlength=4)
    involved = (ans == hi) | (ans == lo)
    high = int(np.sum(ans == hi))
    low = int(np.sum(ans == lo))
    p = PROB[hi[involved]] / (PROB[hi[involved]] + PROB[lo[involved]])
    alternative = {name: float(counts @ np.log(PROB / w)) for name, w in RIVALS.items()}
    endpoints = tilt(p, high)
    sw = np.bincount(np.where((q > 0) | (ans == 3), ans, 2 - ans), minlength=4)
    return dict(
        reads=len(rows),
        by_priority=counts.tolist(),
        by_outward_meter=sw.tolist(),
        alternative=alternative,
        high=high,
        low=low,
        high_compensator=float(p.sum()),
        high_variance_scale=float(np.sqrt((p * (1 - p)).sum())),
        delta=endpoints,
        odds=[float(np.exp(x)) if x is not None else None for x in endpoints],
    )


def report():
    parts = []
    groups = {}
    example = None
    for key in packet.keys():
        rows, targets, data = read(key)
        parts.append(rows)
        groups[key] = measure(rows)
        owner = np.flatnonzero(rows[:, 1] == 0)
        groups[key]["at_zero"] = len(owner)
        if len(owner) and example is None:
            k = owner[0]
            t, h, q, ans, hi, lo = map(int, rows[k])
            example = dict(
                key=key,
                close=t,
                home=h,
                q=q,
                closing_in_neighbor_order=data["closing"][k].tolist(),
                neighbors=archive.inputs(key)[0]["neighbors"][h],
                targets=targets[k].tolist(),
                first=None if ans == 3 else int(targets[k, ans]),
                high=int(targets[k, hi]),
                low=int(targets[k, lo]),
            )
    rows = np.concatenate(parts)
    return dict(
        view=archive.digest(settings.VIEW / "hashes.json"),
        threshold=LIMIT,
        joint=measure(rows),
        vacancies=measure(rows[rows[:, 2] == -1]),
        doubles=measure(rows[rows[:, 2] == 1]),
        starts=groups,
        example=example,
    )


if __name__ == "__main__":
    print(json.dumps(report(), indent=1, allow_nan=False))
