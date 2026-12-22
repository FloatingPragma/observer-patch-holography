"""Trace moving charges and compare all pre-cancellation contact brackets."""

from hashlib import sha256
import json
from math import isqrt
from pathlib import Path

import numpy as np

from ...chime import memory, sphere
from .. import law
from ..natural_return.read import follow
from ..radial.order import links

HERE = Path(__file__).parent
SOURCE = HERE.parent / "seat_wave"
DIGITS = 10**10
PINS = {
    "1963001": (
        "launch_reports.npz",
        "09c13f75a9454b3339f8d2017a93bbf16df7504c3c7a59de4a36eea9a99708d5",
        "larger_receipt.json",
        "a2b051ae5b9431ae7c5c52f0c13b3e46bd521b71a0ffafadaed62320f6ca89ec",
        65,
    ),
    "1973001": (
        "stay_reports.npz",
        "ff12d48fa43daa61bf514c17788feacb8db086cfb5496fa41dcb96bc04812b8f",
        "stay_receipt.json",
        "3b0ee380359afd4fbb265c36af382a14cfd4a22ad1538d56eb0199977fbe87f1",
        63,
    ),
}


def packet(key):
    archive, first, receipt, second, stop = PINS[key]
    for name, expected in ((archive, first), (receipt, second)):
        if sha256((SOURCE / name).read_bytes()).hexdigest() != expected:
            raise ValueError("changed source")
    case = json.loads((SOURCE / receipt).read_bytes())["cases"][key]
    a, b = case["seals"]
    if (
        (a["receiver"], b["receiver"]) != (0, 1279)
        or a["active_sha256"] != b["active_sha256"]
        or not all(r["last_repair"] == case["writes"] >= 97 for r in (a, b))
    ):
        raise ValueError("unmatched settlements")
    with np.load(SOURCE / archive, allow_pickle=False) as data:
        h = json.loads(data[key + "_through"].item())
        lab = data[key + "_orders"]
    if h["passes"] != 97 or lab.shape != (97, 1280, 3) or "seed" in h:
        raise ValueError("wrong prefix")
    return h, lab, stop


def brackets(h, lab):
    """Two sweeps on actual peer order. 0 and T+1 denote censored endpoints."""
    edges, orders = links(h, lab)
    T, n, _ = lab.shape
    endpoints = []
    for forward in (True, False):
        times = np.full((T + 1, n), 0 if forward else T + 1, dtype=np.int32)
        combine = np.maximum if forward else np.minimum
        labels = range(1, T + 1) if forward else range(T, 0, -1)
        for t in labels:
            if t != labels.start:
                times[t] = times[t - 1 if forward else t + 1]
                order = orders[t - 1] if forward else reversed(orders[t])
                for group in order:
                    a, b = edges[group].T
                    times[t, a] = times[t, b] = combine(times[t, a], times[t, b])
            times[t, 0] = t
        endpoints.append(times)
    return np.stack(endpoints, axis=-1)


def select(h, lab, stop):
    codes = sphere._codes(h).reshape(len(h["faces"]), -1, 3)
    trigger = law.trigger(codes)
    edges = [
        dict(zip(ns, ss, strict=True))
        for ns, ss in zip(h["neighbors"], memory.chart(h)[2], strict=True)
    ]
    counts = dict(no_release=0, ambiguous=0, few=0, kept=0)
    rows = []
    for origin, load in enumerate(h["initial_loads"]):
        if load == 1:
            continue
        item = follow(origin, load - 1, codes, lab, edges)
        if item is None or item["t"] > stop:
            counts["no_release"] += 1
            continue
        if item["ambiguous"]:
            counts["ambiguous"] += 1
            continue
        t, j = item["t"], item["j"]
        moves = [u for u, *_, w, _ in item["events"] if u < t and w // 27 != w // 3 % 3]
        moving = sorted(set(moves))
        if len(moving) < 2:
            counts["few"] += 1
            continue
        if not trigger[j, t - 1]:
            raise ValueError("missing detector")
        counts["kept"] += 1
        rows.append(
            dict(
                origin=origin,
                q=load - 1,
                t=t,
                j=j,
                moving=moving,
                closes=item["closes"][1:t],
                hops=moves,
            )
        )
    if len({(item["t"], item["j"]) for item in rows}) != len(rows):
        raise ValueError("duplicated release")
    return counts, rows


def spans(rows, limits):
    for item in rows:
        origin = item["origin"]
        at = [
            (i, home, *map(int, limits[i, home]))
            for i, home in enumerate(item["closes"], 1)
        ]
        for z, start in enumerate(at):
            i, _, p, f = start
            for end in at[z + 1 :]:
                j, _, P, F = end
                if p > P or f > F:
                    raise ValueError("reversed contact bracket")
                if p == 0 or F == len(limits):
                    continue
                m = sum(i < u <= j for u in item["moving"])
                r = j - i - m
                yield dict(
                    origin=origin,
                    start=list(start),
                    end=list(end),
                    moves=m,
                    waits=r,
                    B=(1 + P - p) * (1 + F - f),
                )


def cap(x):
    """Outward integer enclosure of (sqrt(B)-r)/m or sqrt(B)/r for waits only."""
    m, r = x["moves"], x["waits"]
    if m == 0:
        m, r = r, 0
    return (isqrt(x["B"] * DIGITS**2) - r * DIGITS) // m


def summarize(values):
    if not values:
        return dict(count=0)
    tight = min(map(cap, values))
    retained = [v for v in values if cap(v) == tight]
    # Keep every tied interval, including any unresolved ordering within a bin.
    return dict(
        count=len(values),
        origins=len({v["origin"] for v in values}),
        unit_conflicts=sum((v["moves"] + v["waits"]) ** 2 > v["B"] for v in values),
        scale=DIGITS,
        lower=tight,
        upper=tight + 1,
        limiting=retained,
    )


def envelope(groups):
    """Keep enough constraints for every common nonnegative pair of rates."""

    def dominates(x, y):
        return all(x[k] ** 2 * y["B"] >= y[k] ** 2 * x["B"] for k in ("moves", "waits"))

    kept = []
    for group in groups.values():
        for row in group:
            if any(dominates(x, row) for x in kept):
                continue
            kept = [x for x in kept if not dominates(row, x)]
            kept.append(row)
    return sorted(kept, key=lambda row: (row["moves"], row["waits"]))


def read(key):
    h, lab, stop = packet(key)
    counts, cohort = select(h, lab, stop)
    limits = brackets(h, lab)
    groups = dict(moving=[], mixed=[], waiting=[])
    for x in spans(cohort, limits):
        k = "waiting" if not x["moves"] else "mixed" if x["waits"] else "moving"
        groups[k].append(x)
    return dict(
        stop=stop,
        counts=counts,
        cohort=cohort,
        envelope=envelope(groups),
        bounds={k: summarize(v) for k, v in groups.items()},
    )


if __name__ == "__main__":
    print(json.dumps({key: read(key) for key in PINS}, indent=2, allow_nan=False))
