"""Conditional distribution of two separate return readings given all holder clocks."""

from concurrent.futures import ProcessPoolExecutor
from functools import partial
from math import exp, log, sqrt
from pathlib import Path
import argparse
import json

import numpy as np
from scipy.special import gammaln

from . import echo, flight, pulses

# Only ratios enter predictions. Normalize rates to one pulse transfer.
P = exp(((3 + sqrt(5)) / 2 - 3) / 16)
Q = P * exp(-1 / 32)
HOLDER = 13 / P
FACE = 12.5 / Q
LOAD = 13 / Q
JOINT = 13 / 3
RHO = FACE / (1 + HOLDER)


def negative_binomial(limit, stops, ratio):
    """Pr(count=k), k=0,...,limit, at ratio expected counts per stop."""
    if stops == 0:
        return np.ones(1)
    k = np.arange(limit + 1)
    mass = (
        gammaln(stops + k)
        - gammaln(stops)
        - gammaln(k + 1)
        + k * np.log(ratio)
        - (stops + k) * np.log1p(ratio)
    )
    return np.exp(mass)


def load_probability(value, near, remote, marks):
    """Exactly marks ready load questions at nearby holders can coincide."""
    k = np.arange(min(marks, value) + 1)
    b = JOINT / HOLDER
    local = np.exp(
        gammaln(marks + 1)
        - gammaln(k + 1)
        - gammaln(marks - k + 1)
        + k * np.log(b)
        + (marks - k) * np.log1p(-b)
    )
    for n, w in ((near, JOINT), (remote, 0)):
        if n:
            extra = negative_binomial(value, n, (LOAD - w) / (1 + HOLDER))
            local = np.convolve(local, extra)[: value + 1]
    return local[value]


def prediction(route, dwell, links):
    assert route[0] == route[-1] and route[0] not in route[1:-1]
    near = [n for h, n in zip(route[1:-1], dwell, strict=True) if h in links[route[0]]]
    total = sum(dwell)
    adjacent = sum(near)
    far = total - adjacent
    marks = adjacent - len(near)
    a = (LOAD - JOINT) / (1 + HOLDER)
    b = JOINT / HOLDER
    c = LOAD / (1 + HOLDER)
    mean = a * adjacent + b * marks + c * far
    var = a * (1 + a) * adjacent + b * (1 - b) * marks + c * (1 + c) * far
    return dict(
        total=total,
        faces=total * RHO,
        face_var=total * RHO * (1 + RHO),
        loads=mean,
        load_var=var,
        classes=(adjacent, far, marks),
    )


def evaluate(t, links, ratio):
    p = prediction(t.route, t.dwell, links)
    n = p["total"]
    u = t.faces
    v = t.loads
    first = negative_binomial(u, n, RHO)[u]
    without = negative_binomial(u, len(t.dwell), FACE)[u]
    second = load_probability(v, *p["classes"])
    independent = negative_binomial(v, n, LOAD / (1 + HOLDER))[v]
    return dict(
        faces=u,
        dwell=n,
        residual=u - p["faces"],
        calibrated=u - ratio * n,
        reduced_square=(u - p["faces"]) ** 2 / p["face_var"],
        zeros=int(u == 0),
        expected_zeros=(1 + RHO) ** (-n),
        face_gain=log(first / without),
        load_gain=log(second / independent),
        load_residual=v - p["loads"],
        load_square=(v - p["loads"]) ** 2 / p["load_var"],
    )


def training(directory, runs):
    totals = []
    graph = [set() for _ in range(20)]
    for r in runs:
        if r["arm"] != "train":
            continue
        reports, links = echo.observed(echo.packet(directory, r))
        for i, edges in enumerate(links):
            graph[i].update(edges)
        direct = [t for t in echo.excursions(reports, r["origin"]) if len(t.dwell) == 1]
        totals.append(
            (sum(t.faces for t in direct), sum(t.dwell[0] for t in direct), len(direct))
        )
    assert all(len(s) == 3 for s in graph)
    f, d, k = np.array(totals).T
    rho = f.sum() / d.sum()
    se = (f - rho * d).std(ddof=1) * sqrt(len(f)) / d.sum()
    return dict(
        links=[sorted(x) for x in graph],
        ratio=float(rho),
        se=float(se),
        faces=int(f.sum()),
        dwell=int(d.sum()),
        trips=int(k.sum()),
    )


def groups(t):
    yield "all"
    n = len(t.route) - 1
    yield str(n) if n in (2, 4, 5) else "longer"
    if n in (2, 4):
        yield str(n) + (" late" if t.dwell[n // 2 - 1] >= 13 else " early")


def summarize(counts, each, se):
    """Release clusters retain shared contacts and overlapping excursions."""
    n = sum(counts)
    if not n:
        return dict(n=0)
    result = dict(n=n)
    for field in each[0]:
        x = np.array([row[field] for row in each])
        val = x.sum() / n
        err = (x - val * np.array(counts)).std(ddof=1) * sqrt(len(counts)) / n
        if field == "calibrated":
            err = np.hypot(err, se * sum(r["dwell"] for r in each) / n)
        result[field] = [float(val), float(err)]
    return result


def score(directory, runs, fit):
    keys = ("all", "2", "4", "5", "longer", "2 early", "2 late", "4 early", "4 late")
    clusters = []
    for r in runs:
        if r["arm"] != "test":
            continue
        contacts, _ = echo.observed(echo.packet(directory, r))
        batch = {key: [] for key in keys}
        for t in echo.excursions(contacts, r["origin"]):
            reading = evaluate(t, fit["links"], fit["ratio"])
            for key in groups(t):
                batch[key].append(reading)
        clusters.append(batch)
    out = {}
    fields = next(row for b in clusters for row in b["all"]).keys()
    for key in keys:
        sums = [
            {field: sum(r[field] for r in b[key]) for field in fields} for b in clusters
        ]
        out[key] = summarize([len(b[key]) for b in clusters], sums, fit["se"])
    return out


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable checks")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path)
    parser.add_argument("action", choices=("replay", "train", "test", "archive"))
    args = parser.parse_args()
    folder = args.directory
    fitfile = folder / "direct.json"
    if args.action == "archive":
        reports, links = echo.archive()
        trips = echo.excursions(reports, 0)
        values = [evaluate(t, links, RHO) for t in trips]
        print(len(values), {k: sum(r[k] for r in values) for k in values[0]})
    elif args.action == "replay":
        with ProcessPoolExecutor(max_workers=4) as pool:
            checked = list(
                pool.map(partial(echo.replay, folder), pulses.manifest(folder))
            )
        print(len(checked), "releases,", sum(checked), "contacts checked")
    else:
        arms = {
            name: [r for r in pulses.manifest(folder) if r["law"] == name]
            for name in flight.LAWS
        }
        if args.action == "train":
            fit = {name: training(folder, runs) for name, runs in arms.items()}
            with fitfile.open("xb") as f:
                f.write(flight.encode(fit))
            print(json.dumps(fit))
        else:
            fit = json.loads(fitfile.read_bytes())
            print(
                json.dumps(
                    {
                        name: score(folder, runs, fit[name])
                        for name, runs in arms.items()
                    }
                )
            )
