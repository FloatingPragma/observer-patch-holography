"""Confidence bounds on free clock duration without synchronized releases."""

from collections import deque
import json
from math import pi, log, sqrt, asinh, hypot
import numpy as np
from . import clocks, pack
from .pack import A, B, LIMIT
from ..ring_scale import bound

PAD = 1e-6
HALF = pi * (3 + sqrt(5)) / 24
GROUPS = ("all", "stay", "carried")
# Conservative rounded bounds, checked below.
GROW = 111.79
RATIO = 12499.0


def paths(neighbors, start):
    prev = {start: None}
    q = deque([start])
    dist = np.zeros(len(neighbors), dtype=int)
    while q:
        v = q.popleft()
        for i in neighbors[v]:
            if i not in prev:
                dist[i] = dist[v] + 1
                prev[i] = v
                q.append(i)
    if len(prev) != len(neighbors):
        raise ValueError("disconnected chart")
    return dist, prev


def imported(neighbors, start, label):
    # Walk the actual previous references, retaining the latest available
    # close at each source. Self references supply all older versions.
    last = np.zeros(len(neighbors), dtype=int)
    last[start] = label
    for _ in range(label - 1):
        last = np.maximum(last, last[np.asarray(neighbors)].max(1) - 1)
    return last


def upper(p, cap):
    # p is a one-sided upper bound on the probability of the realized
    # answer when all free turns are zero. Extra turns can reduce this
    # angle by at most half the generator span times elapsed duration.
    angle = np.arccos(np.sqrt(p))
    return np.cos(np.maximum(0.0, angle - HALF * cap)) ** 2


def limits(dataset, cut):
    if not len(dataset):
        return dict(n=0, lower=0.0)
    signs, ordinary, stopped = dataset.T
    real = np.where(signs > 0, ordinary, 1 - ordinary)
    frozen = np.where(signs > 0, stopped, 1 - stopped)
    if np.min(real) <= PAD:
        raise ValueError("unresolved reference")
    base = np.log(real - PAD).sum()
    ref = np.minimum(1.0, frozen + PAD)

    def advantage(x):
        return float(base - np.log(upper(ref, x)).sum())

    low, high = 0.0, pi / (2 * HALF)
    if advantage(0.0) > cut:
        for _ in range(48):
            m = (low + high) / 2
            if advantage(m) > cut:
                low = m
            else:
                high = m
    sd = sqrt(np.sum(ordinary * (1 - ordinary)))
    n = int((signs > 0).sum())
    return dict(
        n=len(dataset),
        positive=n,
        predicted=float(ordinary.sum()),
        sd=sd,
        standardized=float((n - ordinary.sum()) / sd) if sd else None,
        frozen_prediction=float(stopped.sum()),
        stopped_log_advantage=advantage(0.0),
        lower=max(0.0, low - 1e-9),
        at_bound=advantage(max(0.0, low - 1e-9)),
    )


def arrivals(info):
    graph = info["neighbors"]
    da, prev = paths(graph, A)
    db, _ = paths(graph, B)
    h = int(da[B])
    path = [B]
    while path[-1] != A:
        path.append(prev[path[-1]])
    anchors = []
    for k in range((LIMIT - 1) // h + 1):
        station = (A, B)[k % 2]
        t = LIMIT - k * h
        last = imported(graph, station, t)
        np.testing.assert_array_equal(last, np.maximum(0, t - (da, db)[k % 2]))
        if anchors and np.any(last > anchors[-1][2]):
            raise ValueError("not a nested past")
        anchors.append((station, t, last))
    return path[::-1], anchors


def readings(info, data, gain):
    args = (info, data["words"], data["labels"], data["delta"])
    p = clocks.forward(*args, gain)
    q = clocks.backwards(*args)
    if p.keys() != q.keys() or set(p) != set(
        zip(*(np.nonzero(data["sign"]) + np.array([1, 0])[:, None]), strict=True)
    ):
        raise ValueError("release mismatch")
    addresses = sorted(p)
    a = np.asarray([p[k] for k in addresses])
    b = np.asarray([q[k] for k in addresses])
    np.testing.assert_array_equal(a[:, :3], b[:, :3])
    gap = np.max(abs(a[:, 3:] - b[:, 3:]), axis=0)
    if max(gap) > PAD or not np.isin(data["sign"], [-1, 0, 1]).all():
        raise ValueError("unresolved signs")
    t, j = np.asarray(addresses).T
    return dict(
        when=t,
        home=j,
        reset=a[:, 0].astype(int),
        origin=a[:, 1].astype(int),
        swaps=a[:, 2].astype(int),
        answers=data["sign"][t - 1, j],
        p=a[:, 3:],
        q=b[:, 3:],
    ), gap


def placement():
    trial = bound.report()
    if trial["rounded"]["total"] >= 0.122944 or trial["rounded"]["chord"] < 0.1365708:
        raise ValueError("changed interval")
    z = trial["paired_charts"]
    c = 0.1365708
    u = 76.7295
    margin = 4 * asinh(u * c / 2) - u * 0.122944
    if (
        margin <= 0
        or (hypot(1, u * c / 2) + u * c / 2) ** 2 <= GROW
        or z["total_radius_ratio"] <= RATIO
    ):
        raise ValueError("wrong margins")
    return dict(u_floor=u, margin=margin, travel=RATIO, leg=GROW)


def report():
    info, data, gain = pack.load()
    path, anchors = arrivals(info)
    points, gap = readings(info, data, gain)
    cal = placement()
    tests = len(anchors) * len(GROUPS)
    cut = log(tests * 100.0)
    result = []
    best = {name: 0.0 for name in GROUPS}
    for k, (station, t, last) in enumerate(anchors):
        eligible = points["when"] <= last[points["home"]]
        out = {}
        for group in GROUPS:
            take = eligible.copy()
            if group != "all":
                take &= (points["swaps"] > 0) == (group == "carried")

            def score(which):
                return limits(
                    np.column_stack([points["answers"], points[which]])[take], cut
                )

            one, two = score("p"), score("q")
            val = min(one["lower"], two["lower"])
            total = val * (RATIO - 1) * GROW**k
            out[group] = dict(
                **one,
                alternative=two["lower"],
                reset=int(np.sum(points["reset"][take] > 0)),
                two_writes=total,
                fast_cycles=total * (3 + sqrt(5)) / 24,
            )
            best[group] = max(best[group], total)
        result.append(dict(k=k, home=station, label=t, groups=out))
    return dict(
        path=path,
        clock=cal,
        tests=tests,
        log_threshold=cut,
        forecast_gap=gap.tolist(),
        all_releases=len(points["when"]),
        lower=best,
        pasts=result,
    )


if __name__ == "__main__":
    print(json.dumps(report(), indent=1, allow_nan=False))
