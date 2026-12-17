"""Independent ordered-simplex check of all nine releases and exterior means."""

import json
from itertools import pairwise, product
from math import exp, pi

import networkx as nx
import numpy as np

from . import joint_audit as other
from .outer_check import chart_setup, read
from .outer_echo import EDGES, NAMES
from .registration import HERE, digest


def instrument(raw):
    chart = read("outer_chart")
    assert raw["support"] == digest(HERE / "outer_chart.json")
    setup = chart_setup(
        chart,
        read("compass_source")["names"],
        raw["panels"]["P"] + raw["panels"]["W"],
        read("light_capture"),
    )
    c, area, eye, edges, base, pulse = setup
    # Integer gradients have exactly zero curl and no exterior support.
    for site, neighbors in [("P", "KVW"), ("V", "PXH"), ("W", "PZY")]:
        gradient = sum(base[x] - base[site] for x in neighbors)
        assert np.count_nonzero(gradient) == 3 and not gradient[eye].any()
        assert not (c.T @ gradient).any()
    graph = nx.Graph([tuple(e) for e in EDGES])
    f = np.stack([edges[e] for e in EDGES])
    shifts = {s: f @ (base[s] - base["P"]) for s in NAMES}
    # Pull eight electric questions back through each empty evolution.
    modes = []
    means = {s: [] for s in NAMES}
    v, b = f.copy(), np.zeros((8, len(area)))
    for t in range(10):
        if t < 3:
            assert not (v @ pulse).any()
        q = (c.T @ v.T).T
        modes.append(3 * (q + 1j * b))
        for s in NAMES:
            means[s].append(v @ base[s])
        b = b + q / (3 * area)
        v = v - (c @ b.T).T / 3
    return setup, (
        graph,
        EDGES,
        np.array(modes),
        {k: np.array(m) for k, m in means.items()},
        shifts,
    )


def envelope(survey, start, end, route, order):
    # The norm of an affine displacement is convex on each dwell cube.
    # Include the parked evolution after the last exchange as well.
    _, _, modes, _, shifts = survey
    choices = []
    for t, group in enumerate(order):
        a = route[t]
        sites = [a] + [e.replace(a, "") for e in group if a in e]
        choices.append([(shifts[u] - shifts[start]) @ modes[t] for u in sites])
    peak = 0
    for stop in (6, 10):
        wait = (shifts[end] - shifts[start]) @ modes[5:stop].sum(0)
        for corner in product(*choices):
            peak = max(peak, 2 * other.CHI * np.linalg.norm(wait + sum(corner)))
    return peak


def signed(survey, start, order):
    live = {start}
    for group in order:
        live = live.union(*(set(l) for l in group if live.intersection(l)))
    j = dict.fromkeys(EDGES, 0j)
    q = dict.fromkeys(EDGES, 0.0)
    p = dict.fromkeys(NAMES, 0.0)
    bound = cap = 0
    for end in sorted(live):
        mass, terms, route, radius = other.integral(
            survey,
            start + end,
            order,
            occupation_rule=lambda cross: other.simplex(cross, degree=5),
        )
        assert abs(mass.imag) < 1e-10 and mass.real > 0
        p[end] = mass.real
        bound = max(bound, radius)
        cap = max(cap, envelope(survey, start, end, route, order))
        for t, (a, b) in enumerate(pairwise(route)):
            for e in order[t]:
                if a in e:
                    sign = 1 if e[0] == a else -1
                    j[e] += sign * terms[t]
                    if a != b:
                        q[e] += sign * mass.real
    assert (
        abs(sum(p.values()) - 1) < 1e-10
        and max(abs(v.imag) for v in j.values()) < 1e-10
    )
    return (
        np.array(list(p.values())),
        np.array(list(q.values())),
        np.array(list(j.values())).real,
        bound,
        cap,
    )


def records(setup, order, j, q):
    c, area, eye, edges, base, pulse = setup
    field = np.column_stack([base[k] for k in NAMES])
    phi = np.zeros((len(area), len(NAMES)))
    samples = []
    for t in range(10):
        if t == 2:
            field += pulse[:, None] / 2
        charge = field.copy()
        if t < len(order):
            for e in order[t]:
                i = EDGES.index(e)
                charge -= np.outer(edges[e], j[:, i])
                field -= np.outer(edges[e], q[:, i])
        phi -= c.T @ charge / 3
        field += c @ (phi / area[:, None]) / 3
        if t in (5, 9):
            samples.append(field[eye])
    return np.array(samples)


def make():
    raw = read("outer_returns")
    trials = read("packet_returns")
    card = read("packet_map")
    order = raw["opened"][0]["order"]
    assert raw["opened"][0]["cut"] == 2
    setup, survey = instrument(raw)
    p, q, j, bounds, caps = map(
        np.stack, zip(*(signed(survey, s, order) for s in NAMES), strict=True)
    )
    assert max(caps) < 0.44
    all_means = records(setup, order, j, q)
    M = np.max(np.abs(np.stack(list(survey[3].values()))[:, :5]))
    D = np.max(np.linalg.norm(survey[2][:5], axis=2)) * 2 / 108
    radius = max(bounds)
    assert D < 0.1 and M <= 2 and radius < 1
    assert (
        np.max(abs(q).sum(axis=1)) <= 5
        and np.max(abs(j).sum(axis=1)) <= 5 * pi * pi / 48
    )
    # Analytic integration error per path, separate from round-off.
    r = 15
    peak = (1 + r) * exp((0.1 * 2 * radius + 5 / 108) * r + (0.1 * r) ** 2 / 2)
    error = 10 * (1 + pi**2 / 32) ** 9 * peak * 2 ** (-18) / r**10
    # Open the blinded grid only for this independent forward check.
    grid, run = read("packet_grid"), read("packet_trials")
    assert run["input"] == digest(HERE / "packet_grid.json")
    mixes = (
        1 / 9
        + grid["radius"]
        * np.array(run["opened"])
        @ (np.array(grid["allocation"]) / grid["scale"]).T
    )
    assert np.min(mixes) > 0.0019
    dates = np.array([next(n for n, g in enumerate(order, 1) if e in g) for e in EDGES])
    # Each prefix uses only signed conservation. Withheld site counts
    # are from fresh stops, independently of the field means.
    frames = [np.eye(9)]
    for moves in order:
        x = frames[-1].copy()
        for e in moves:
            k = EDGES.index(e)
            x[:, NAMES.index(e[0])] -= q[:, k]
            x[:, NAMES.index(e[1])] += q[:, k]
        frames.append(x)
    assert np.max(abs(x - p)) < 1e-10
    weights = np.array([[m.get(k, 0) for k in NAMES] for m in trials["key"]])
    site = read("packet_sites")
    site_gap = np.max(
        abs(
            np.array(site["records"]) / site["trials"]
            - np.einsum("ij,tjk->itk", weights, frames)[:, None]
        )
    )
    assert site_gap < 4e-7
    results = {}
    for h, block in zip("PW", np.split(all_means, 2, axis=1), strict=True):
        info = card["homes"][h]["certificate"]
        gap = abs(q - info["net"])
        end = abs(p - info["terminal"])
        assert (gap <= info["net_error"]).all() and (
            end <= info["terminal_error"]
        ).all()
        lab = trials["labs"][h]

        def convert(a):
            return 64 * (2 * np.asarray(a, float) / trials["shots"] - 1)

        obs = np.stack([convert(lab["calibration"][s]) for s in NAMES], axis=-1)
        unknown = np.stack([convert(t["field"]) for t in lab["trials"]], axis=-1)
        a = np.max(abs(obs - block))
        b = np.max(abs(unknown - block @ weights.T))
        assert a < 5e-9 and b < 5e-9
        picked = grid["detectors"][h]
        direct = 64 * (2 * np.asarray(run["reports"][h], float) / run["shots"] - 1)
        grid_gap = np.max(abs(direct - mixes @ block[1, picked, :].T))
        assert grid_gap < 2e-8
        stationary = {
            k: 64 * (2 * np.asarray(v, float) / raw["trials"] - 1)
            for k, v in raw["surveys"][h]["pilots"].items()
        }
        seq = np.array([stationary[y] - stationary[x] for x, y in EDGES])
        largest = 0
        for n in trials["stops"]:
            u = seq[np.arange(8), n - dates]
            v = seq[np.arange(8), n - dates - 1]
            largest = max(largest, (abs(u - v) + abs(v) + 6 * 5e-9).sum(axis=0).max())
        assert largest < 1.12 and 9 * largest * error < 6e-12
        results[h] = {
            "grid": grid_gap,
            "response_gain": largest,
            "crossings": gap.max(),
            "terminal": end.max(),
            "launched": a,
            "blinded": b,
        }
    return {
        "manifest_sha256": raw["manifest_sha256"],
        "map": digest(HERE / "packet_map.json"),
        "trials": digest(HERE / "packet_trials.json"),
        "maximum_mean": M,
        "drive": D,
        "radius": radius,
        "path_error": error,
        "max_displacement": max(caps),
        "site_gap": site_gap,
        "homes": results,
    }


if __name__ == "__main__":
    print(json.dumps(make(), separators=(",", ":")))
