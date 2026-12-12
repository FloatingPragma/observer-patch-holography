"""Use the cycle projection to remove an unmeasurable gradient error."""

import argparse
import json
from fractions import Fraction as F
from hashlib import sha256

import numpy as np

from . import read


def aperture(g, weight, radiation, D, M, den):
    # g carries a factor den. weight counts selected ends (zero through two).
    # g0 is twice the weighted gradient in these integer units.
    g0 = g * weight
    divergence = g0 @ D.T
    cycle = g0 * den - divergence @ M.T
    read.require(not (cycle @ D.T).any(), "Transverse residual")
    read.require((cycle * (cycle - g0 * den)).sum() == 0, "Orthogonal splitting")
    base = F(int((g0 * g).sum()), 36 * den**2 * len(g))
    coefficient = F(int((cycle**2).sum()), 72 * den**4 * len(g))
    error = 2 * read.root(coefficient * radiation)
    return [base - error, base + error + radiation]


def check(block, apparatus, old):
    D, M, _, den = apparatus
    D = np.array(D.tolist(), dtype=int)
    M = np.array([[int(t) for t in row] for row in M.tolist()], dtype=object)
    sites = block["layout"]
    q = np.array(list(read.assignments(block["charge"])), dtype=object)
    g = q @ M[:, sites].T
    radiation = F(block["released_work"]) - F(block["minimum_gradient"])
    core = aperture(g, abs(D[sites[:-1]]).sum(0), radiation, D, M, den)
    p = sites[-1]
    probe = aperture(g, abs(D[p]), radiation, D, M, den)
    whole = F(block["released_work"])
    edges = g**2 @ abs(D.T)
    _, arm, owner = min(
        (edges[t, sites[i]], int(t), sites[i])
        for t, i in zip(*np.where(q == -3), strict=True)
    )
    limit = aperture(
        g[arm : arm + 1],
        abs(D[owner]),
        F(block["uniform_residual_upper"]) ** 2 / 18,
        D,
        M,
        den,
    )
    hi = limit[1]
    read.require(
        old["nine"][0] <= core[0] <= core[1] <= old["nine"][1]
        and old["min_lower_price"][0] <= hi <= old["min_lower_price"][1],
        "Refinement",
    )
    return {
        "probe": p,
        "sector": old["sector"],
        "nine": core,
        "all_but_probe": [whole - probe[1], whole - probe[0]],
        "any_blank": [core[0], whole - probe[0]],
        "cap_upper": hi,
        "witness": {"owner": owner, "word": q[arm].tolist(), "price": limit},
    }


def run():
    baseline = read.run()
    record = read.HERE / "receipt.json"
    read.require(
        record.read_text() == json.dumps(baseline, default=str, indent=2) + "\n",
        "Baseline",
    )
    graph = json.loads(
        (read.HERE.parent / "partner_profile/readings.json").read_text()
    )["surveys"]["level1"]
    inputs = json.loads((read.ROW13 / "uniform_release/readings.json").read_text())
    inputs = inputs["outcomes"]
    meter = read.meter(graph)
    prices = {}
    for block, old in zip(inputs, baseline["readings"], strict=True):
        p = block["layout"][-1]
        prices[p, block["charge"]] = check(block, meter, old)
    result = {}
    for i, j in [(7, 9), (7, 7), (9, 9), (9, 7)]:
        a, b = prices[i, 0], prices[j, 1]
        cap = min(a["cap_upper"], b["cap_upper"])
        data = {"cap": cap}
        for channel in ("nine", "all_but_probe", "any_blank"):
            difference = read.difference(a[channel], b[channel])
            data[channel] = difference
            data[channel + "_worst_lower"] = difference[0] - cap
        result[f"N{i}_P{j}"] = data
    return {
        "baseline_sha256": sha256(record.read_bytes()).hexdigest(),
        "readings": list(prices.values()),
        "difference": result,
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--create", action="store_true")
    result = run()
    read.display(result)
    path = read.HERE / "tight.json"
    payload = json.dumps(result, default=str, indent=2) + "\n"
    if parser.parse_args().create:
        with path.open("x") as out:
            out.write(payload)
    read.require(path.read_text() == payload, "Receipt drift")
