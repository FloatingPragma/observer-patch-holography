"""Post-forecast consistency, remote receivers and counterfactuals."""

import json
from collections import Counter
from itertools import pairwise

import networkx as nx
import numpy as np

from ..echo.acquire import BASE, stream
from ..echo.solve import window
from .protocol import hidden, inputs
from .reader import CONTRASTS, GUARD, panel, returns
from .source import native, panels, read, register, save
from .transfer import digests, freeze, predict


def compare_archive(reg, fields):
    rows = stream.read_verified("catalogue/central.json", reg["records"], stream.ROOT)
    channel = {tuple(x - BASE for x in e["owners"]): e for e in rows}
    links, change = {}, Counter()
    graph = nx.Graph()
    for (_, a, b), f in zip(reg["order"], fields, strict=True):
        e = channel[a, b]
        d = [q - p for p, q in zip(e["charges_in"], e["charges_out"], strict=True)]
        assert d == [f, -f] and f == e["flux"]
        links[a, b] = f
        links[b, a] = -f
        change[a] += f
        change[b] -= f
        graph.add_edge(a, b)
    assert sum(change.values()) == 0
    loops = []
    for loop in nx.cycle_basis(graph, 1118):
        b = loop.index(min(loop))
        l1 = loop[b:] + loop[:b]
        closed = min(l1 + l1[:1], (l1 + l1[:1])[::-1])
        loops.append([closed, sum(links[p] for p in pairwise(closed))])
    return {
        "endpoint_charge_changes": 2 * len(fields),
        "sum_per_home_on_enrolled_links": {str(x): change[x] for x in reg["sites"]},
        "oriented_cycle_sums": sorted(loops),
    }


def held_scores(reg, keys, forecast, shots):
    totals = Counter()
    errors = []
    for name in keys:
        estimate = forecast[name]
        for i, row in enumerate(shots[name]):
            mode = "charged" if i % 4 < 2 else "colour"
            for k, n in enumerate(row):
                lo, hi = window(n, reg["shots"])
                totals[mode] += 1
                for tag in ("direct", "erase", "opposite"):
                    p = estimate[tag][i][k]
                    totals[mode + "_" + tag + "_misses"] += int(
                        not lo - GUARD <= p <= hi + GUARD
                    )
                    if tag == "direct":
                        errors.append(abs(n / reg["shots"] - p))
    return {**totals, "largest_error": max(errors)}


def alias(reg, match):
    """Check the ambiguous pair with native probes on both guides."""
    alternatives = match["six"]
    assert len(alternatives) == 2
    x, y = alternatives
    assert x[:1] + x[2:0:-1] + x[3:] == y and x[1] != x[2]
    s = reg["sites"].index(1104)
    checks = {}
    for h in (0, 1):
        for j in CONTRASTS:
            sampled = np.array([native(reg, h, f, 1104, j, 32) for f in alternatives])
            diff = abs(sampled[0, :, s] - sampled[1, :, s])
            assert np.max(diff[:6]) < 1e-12
            if h == 0:
                assert np.max(diff) < 1e-12
            else:
                assert diff[6] > 1e-6
            checks[f"{h}/{j}"] = {
                "max_first_six": float(max(diff[:6])),
                "seventh": float(diff[6]),
                "max_through_32": float(max(diff)),
            }
    return checks


def evaluate():
    assert read("frozen.json") == freeze()
    assert read("seal.json") == digests(
        ["frozen.json", "seed.json", "local.json", "forecast.json"]
    )
    seed = int(read("seed.json")["seed"])
    train = read("local.json")
    assert json.loads(json.dumps(inputs(seed))) == train
    reg = train["registration"]
    forecast = read("forecast.json")
    assert predict(reg, train["counts"]) == forecast
    held = read("held.json")
    assert hidden(seed) == held
    _, seen = register()
    fresh = panels(reg, seed)
    full = seen | fresh
    assert full.keys() == forecast.keys() == held.keys()
    n6 = Counter()
    for name, f in full.items():
        part = forecast[name]
        assert [f] == part["seven"] == part["fields"]
        assert f in part["six"]
        n6[str(len(part["six"]))] += 1
    errors = []
    for h in (0, 1):
        cfg = panel(reg, h)
        for j in CONTRASTS:
            bare = np.asarray(list(full.values()))
            analytic = np.array([returns(cfg, bare, j, v + 1) for v in range(8)]).T
            internal = np.array([native(reg, h, f, 1104, j, 8) for f in full.values()])
            errors.append(
                float(abs(analytic - internal[:, :, reg["sites"].index(1104)]).max())
            )
    return {
        **digests(["seal.json", "held.json"]),
        "survivors_after_six": dict(n6),
        "unique_after_seven": len(full),
        "largest_batch": max(r[3] for e in forecast.values() for r in e["log"]),
        "native_max_error": max(errors),
        "matched_pair": alias(reg, forecast["matched"]),
        "archive": compare_archive(reg, forecast["matched"]["fields"][0]),
        "development": held_scores(reg, seen, forecast, held),
        "fresh": held_scores(reg, fresh, forecast, held),
    }


if __name__ == "__main__":
    checks = evaluate()
    save("result.json", checks)
    print(json.dumps(checks, indent=2))
