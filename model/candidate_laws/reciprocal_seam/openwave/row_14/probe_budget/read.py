"""Interval comparison of four complete released field distributions."""

import argparse
import json
from fractions import Fraction as F
from hashlib import sha256
from math import isqrt
from pathlib import Path

import numpy as np

from ..paired_work.compare import MANIFEST, ROW13, assignments, meter, require

HERE = Path(__file__).resolve().parent
SCALE = 10**12


def root(x):
    n = isqrt(int(x * SCALE**2))
    require(F(n, SCALE) ** 2 <= x < F(n + 1, SCALE) ** 2, "Root bound")
    return F(n + 1, SCALE)


def interval(gradient, excess):
    cross = 2 * root(gradient * excess)
    return [max(F(), gradient - cross), gradient + cross + excess]


def difference(a, b):
    return [a[0] - b[1], a[1] - b[0]]


def read(block, graph, apparatus):
    D, M, _, den = apparatus
    sites, s = block["layout"], block["charge"]
    p = sites[-1]
    q = np.array(list(assignments(s)), dtype=object)
    require(q.shape == (81, 10) and np.all(q.sum(1) == 0), "Inventory")
    D = np.array(D.tolist(), dtype=int)
    M = np.array(M[:, sites].tolist(), dtype=object).astype(object)
    # Python integers keep the large grounded-inverse denominator exact.
    g = q @ np.array([[int(t) for t in row] for row in M], dtype=object).T
    expected = np.zeros((81, 80), dtype=object)
    expected[:, sites] = q
    require(np.array_equal(g @ D.T, den * expected), "Each observer divergence")
    require(len(graph) == 105 and np.sum(abs(D[p])) == 3, "Probe degree")
    radial = F(s, 6)
    remainder = g + s * den * D[p].astype(object)
    require(
        np.all(remainder @ D[p] == 0)
        and (g**2).sum() - (remainder**2).sum() == 81 * 18 * den**2 * radial,
        "Radial price",
    )
    share = g**2 @ abs(D.T)
    normalization = 36 * den**2
    prices = [F(int(t), 81 * normalization) for t in share.sum(0)]
    require(sum(prices) == F(block["minimum_gradient"]), "Complete price")
    whole = F(block["released_work"])
    excess = whole - sum(prices)
    require(0 <= excess <= F(block["uniform_residual_upper"]) ** 2 / 18, "Radiation")
    probe = interval(prices[p], excess)
    probe[0] = max(probe[0], radial / 2)
    core = interval(sum(prices[i] for i in sites[:-1]), excess)
    nearby = [whole - probe[1], whole - probe[0]]
    require(core[0] <= nearby[1], "Nonnegative blank region")
    limit = min(
        F(int(share[r, sites[i]]), normalization)
        for r, i in zip(*np.where(q == -3), strict=True)
    )
    cap = interval(limit, F(block["uniform_residual_upper"]) ** 2 / 18)
    cap[0] = max(cap[0], F(1, 12))
    return {
        "probe": p,
        "sector": s,
        "whole": whole,
        "radial": radial,
        "probe_share": probe,
        "nine": core,
        "all_but_probe": nearby,
        "min_lower_price": cap,
        "any_blank": [core[0], nearby[1]],
    }


def run():
    hashes = {}

    def get(path):
        data = path.read_bytes()
        hashes[str(path.relative_to(ROW13.parent))] = sha256(data).hexdigest()
        item = json.loads(data)
        require(
            item["level1_manifest_sha256"] == MANIFEST
            and item["release"] == "20261203-electric-seams-v1",
            "Release",
        )
        return item

    graph = get(HERE.parent / "partner_profile/readings.json")["surveys"]["level1"]
    source = get(ROW13 / "uniform_source/readings.json")
    rel = get(ROW13 / "uniform_release/readings.json")
    require(
        source["sphere_sha256"] == rel["sphere_sha256"]
        and source["wasm_sha256"] == rel["wasm_sha256"],
        "Mixed sphere",
    )
    meter_data = meter(graph)
    prices = {}
    for block in rel["outcomes"]:
        p = block["layout"][-1]
        require(
            block["layout"] == source[{7: "neutral", 9: "positive"}[p]]["sites"]
            and block["native_words_per_collar"] == 81 * 48,
            "Original assignment",
        )
        prices[p, block["charge"]] = read(block, graph, meter_data)
    result = {}
    for i, j in [(7, 9), (7, 7), (9, 9), (9, 7)]:
        n, r = prices[i, 0], prices[j, 1]
        whole = n["whole"] - r["whole"]
        data = {
            "whole": whole,
            "half_radial": whole + F(1, 12),
            "full_radial": whole + F(1, 6),
            "critical_fraction": -6 * whole,
        }
        for channel in ("nine", "all_but_probe", "any_blank"):
            value = difference(n[channel], r[channel])
            data[channel] = value
            data[channel + "_charge_shift"] = [v - F(1, 12) for v in value]
        result[f"N{i}_P{j}"] = data
    return {
        "inputs": hashes,
        "level1_manifest_sha256": MANIFEST,
        "readings": list(prices.values()),
        "difference": result,
    }


def display(result):
    def approx(value):
        if isinstance(value, list):
            return [approx(v) for v in value]
        if isinstance(value, dict):
            return {k: approx(v) for k, v in value.items()}
        return round(float(value), 8)

    print(approx(result["readings"]))
    print(approx(result["difference"]))


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--create", action="store_true")
    result = run()
    display(result)
    saved = HERE / "receipt.json"
    payload = json.dumps(result, default=str, indent=2) + "\n"
    if parser.parse_args().create:
        with saved.open("x") as out:
            out.write(payload)
    require(saved.read_text() == payload, "Receipt drift")
