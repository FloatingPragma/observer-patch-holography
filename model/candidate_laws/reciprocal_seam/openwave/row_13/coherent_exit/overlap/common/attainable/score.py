"""A positive split with one route per output and a coherent exchange analyzer."""

import argparse
import json
from collections import Counter
from fractions import Fraction as F
from hashlib import sha256
from itertools import pairwise
from math import isqrt

import networkx as nx
import numpy as np

from .....uniform_release.measure import compile_words
from .....uniform_source.measure import colour_arms
from ...routes import MANIFEST, adjacency, kernel, require, sharp_words, source
from .arms import HERE, SCALE, advance, controls, steps

LOOPS = HERE / "loops.json"
RAW = HERE / "receipt.json"


def splitter(holder, graph):
    v = dict.fromkeys(holder, 1)
    for _ in range(10):
        v = {i: value + sum(v.get(h, 0) for h in graph[i]) for i, value in v.items()}
    loads = Counter()
    for i, j in holder.items():
        loads[j] += v[i] ** 2
    M = max(loads.values())
    success = sum(loads.values())
    fail = sum(M - loads[j] for j in range(81))
    require(success + fail == 81 * M and len(loads) == 15, "complete splitter")
    return v, M, F(success, 81 * M)


def colours(holder, movements):
    six = colour_arms()[0]
    launches = list(sharp_words(1))
    words = {}
    for i, j in holder.items():
        items = set()
        for row in six:
            it = iter(row)
            src = [next(it) if x == 1 else (4 if x == 0 else 5) for x in launches[j]]
            items.add(tuple(src[u] for u in movements[i]))
        require(len(items) == 48, "colour multiplicity")
        words[i] = items
    return words


def norm6(e, b, C, corners):
    """Six times the squared norm in grid units with arbitrary-size integers."""
    x = e.astype(object)
    y = b.astype(object)
    return 6 * (x @ x) + (y * corners) @ y - 2 * ((x @ C) @ y)


def residual(E, B, C, k, loops):
    require(loops.shape == (63, 11, 26) and abs(loops).max() <= 50, "integer programme")
    cur = loops @ C[:, :26].T
    X, Y = -E, -B
    for t in range(11):
        X = X + SCALE * cur[:, t, :]
        if t < 10:
            X, Y = advance(X, Y, C, k)
    maximum = max(norm6(x, y, C, k) for x, y in zip(X, Y, strict=True))
    # Rounding cost in norm per step <= 30 grid units. Include the
    # grounded gradient rounding separately and the 10 detector steps.
    err = 30 * (2108 + 10) + 11
    bound = F(isqrt(maximum // 6) + 1 + err, SCALE)
    require(bound < F(28, 10**5), "closing error")
    return cur, bound


def check_programmes(g, end, cur):
    """One marked +1 stock at end[0] with owner 1 vacant. Both are returned."""
    return [compile_words(g, (end[0],), row[:, None, :]) for row in cur]


def transfer(tree, edges, left, right, occ):
    path = nx.shortest_path(tree, left, right)
    row = occ.copy()
    steps = list(pairwise(path))
    shifts = np.zeros(len(edges), dtype=int)
    for a, b in steps + steps[:-1][::-1]:
        e = tuple(sorted((a, b)))
        shifts[edges.index(e)] += row.get(e[1], 0) - row.get(e[0], 0)
        x, y = row.pop(a, None), row.pop(b, None)
        if x is not None:
            row[b] = x
        if y is not None:
            row[a] = y
    return shifts, row, 0 if not steps else 2 * len(steps) - 1


def run():
    require(
        steps() == "adb6e2b068d7ba21e491fce88a16b0406e0f6b3f4035b59d5c57416717c395d2",
        "sharp routes changed",
    )
    data, g = source()
    require(data["release"] == "20261203-electric-seams-v1", "release")
    require(kernel() == 36, "native charge columns")
    launch = HERE.parents[3] / "uniform_source/readings.json"
    require(
        sha256(launch.read_bytes()).hexdigest()
        == "118ae21dd4ddfc19ea0fb095c20e93f7276904fe8ff8bd68f827f03e3da06ddc",
        "source changed",
    )
    field, terms = controls()
    E, B, C, k = field
    g, tree, edges, end, holder, movements, words, T = terms
    idx = {i: t for t, i in enumerate(words)}
    require(
        len(holder) == 63 and 1 not in end and not nx.is_connected(g.subgraph(end[:9])),
        "split placement",
    )
    graph = adjacency(list(sharp_words(1)))
    v, M, p = splitter(holder, graph)
    weight = sum(x * x for x in v.values())
    palette = colours(holder, movements)
    loops = np.array(json.loads(LOOPS.read_bytes()), dtype=np.int64)
    cur, err = residual(*field, loops)
    require(
        sha256(LOOPS.read_bytes()).hexdigest()
        == "9a34698912460ddea9d047be07beb8a16a3a57fd9ab9ab946a209079a74feb86",
        "analyzer changed",
    )
    plans = check_programmes(g, end, cur)
    r = F(data["positive"]["residual_radius"])
    require(2 * (r + err) < F(4, 1000), "visibility margin")
    vis = 1 - (2 * (r + err)) ** 2 / 72
    upper = bare = copied = F()
    n = 0
    costs = []
    for i, q in words.items():
        for h in graph[i]:
            if h not in words:
                continue
            a, b = [k for k in range(10) if q[k] != words[h][k]]
            # Every individual resolved colour word must have its partner.
            transported = set()
            for x in palette[i]:
                y = list(x)
                y[a], y[b] = y[b], y[a]
                transported.add(tuple(y))
            require(transported == palette[h], "missing signed colour partner")
            diff, out, count = transfer(tree, edges, end[a], end[b], dict(zip(end, q)))
            u, t = idx[i], idx[h]
            require(
                out == dict(zip(end, words[h])) and np.array_equal(T[t] - T[u], diff),
                "active arm",
            )
            # A reversible placement puts the first +1 at end[0]. The
            # forward and return transfers cancel their own currents.
            y = next(site for site in end if out[site] == 1)
            move, tmp, length = transfer(tree, edges, y, end[0], out)
            undo, orig, _ = transfer(tree, edges, y, end[0], tmp)
            require(
                tmp[end[0]] == 1 and orig == out and not (move + undo).any(), "marker"
            )
            costs.append(
                count + plans[u]["exchanges"] + plans[t]["exchanges"] + 22 * length
            )
            # The uncorrected active-minus-idle displacement is t_i-t_h.
            squared = norm6(E[u] - E[t], B[u] - B[t], C, k)
            low = max(
                F(), F(isqrt(squared // 6), SCALE) - 2 * (r + F(30 * 2108 + 11, SCALE))
            )
            term = F(v[i] * v[h], weight)
            bare += term / (1 + low**2 / 216)
            upper += term
            if holder[i] == holder[h]:
                copied += term
            n += 1
    require(7 < upper * vis and bare < 7 and copied < 7, "signal or control")
    return dict(
        release=data["release"],
        level1_manifest_sha256=MANIFEST,
        delay=2108,
        sharp_sha256=steps(),
        loops_sha256=sha256(LOOPS.read_bytes()).hexdigest(),
        occupied=end,
        inputs=len(set(holder.values())),
        assignments=len(holder),
        directed=n,
        colours_per_assignment=48,
        controller_M=M,
        weights=list(v.items()),
        given_herald=str(p),
        including_herald=str(p / 108),
        unsplit_given_herald=str(1 - p),
        pulse_error_upper=str(err),
        visibility_lower=str(vis),
        score_lower=str(upper * vis),
        score_upper=str(upper),
        per_herald_upper=str(p * upper),
        input_tape_upper=str(copied),
        route_tape=0,
        no_loops_upper_millionths=-((-bare * 10**6) // 1),
        analyzer_exchanges=[min(costs), max(costs)],
        programmes=plans,
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--create", action="store_true")
    args = p.parse_args()
    result = run()
    s = json.dumps(result, indent=1) + "\n"
    if args.create:
        with RAW.open("x") as f:
            f.write(s)
    else:
        require(RAW.read_text() == s, "score receipt mismatch")
    for name in (
        "score_lower",
        "score_upper",
        "given_herald",
        "including_herald",
        "per_herald_upper",
        "input_tape_upper",
        "no_loops_upper_millionths",
        "analyzer_exchanges",
    ):
        print(
            name,
            float(F(result[name])) if isinstance(result[name], str) else result[name],
        )
