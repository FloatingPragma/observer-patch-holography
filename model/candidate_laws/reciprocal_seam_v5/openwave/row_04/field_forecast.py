"""Two early charge records predict a third observer's later intensity."""

import json
from math import cos, hypot, pi, sin
from pathlib import Path

import networkx as nx
import numpy as np

from . import field_release, field_sites

OUT = Path(__file__).with_suffix(".json")
SEED, TRIALS = 2026121704, 2**18
EARLY, HELD = list(range(1, 5)), list(range(5, 13))
PHASES = {"sharp": None, "0": 0, "+pi/2": pi / 2, "-pi/2": -pi / 2, "pi": pi}


def panel(case):
    """Build the transfer from charge, schedule and contact distances alone."""
    names = case["keys"]
    tag, _, layers = field_release.layout(case)
    graph = nx.Graph([e for layer in layers for e in layer])
    distance = nx.single_source_shortest_path_length(graph, tag)
    assert nx.is_tree(graph) and case["inner_flux_zero"]
    prices = np.array([distance[i] for i in range(len(names))]) * (
        (case["tag_charge"] - case["bg"]) ** 2 / 108
    )
    g = pi / 4
    u = np.eye(len(names))
    for layer in layers:
        step = np.diag(np.exp(-1j * prices))
        for i, j in layer:
            d = (prices[i] - prices[j]) / 2
            w = hypot(g, d)
            h = np.array([[d, -g], [-g, -d]])
            phase = np.exp(-1j * (g + (prices[i] + prices[j]) / 2))
            step[np.ix_([i, j], [i, j])] = phase * (
                cos(w) * np.eye(2) - 1j * (sin(w) / w) * h
            )
        u = step @ u
    for peer in sorted(graph[tag], key=lambda j: names[j]):
        held = min(
            (i for i in graph if i not in (tag, peer)),
            key=lambda i: (-distance[i], names[i]),
        )
        yield (tag, peer, held), graph.degree, u


def model(u, homes):
    """Affine responses to population imbalance and two launch quadratures."""
    tag, peer, held = homes

    def row(i, n):
        a, b = np.linalg.matrix_power(u, n)[i, [tag, peer]]
        z = a.conjugate() * b
        return [
            (abs(a) ** 2 + abs(b) ** 2) / 2,
            (abs(a) ** 2 - abs(b) ** 2) / 2,
            z.real,
            -z.imag,
        ]

    learn = np.array([row(i, n) for i in (tag, peer) for n in EARLY])
    target = np.array([row(held, n) for n in HELD])
    return learn[:, 0], np.linalg.pinv(learn[:, 1:]), target


def forecast(design, early):
    """Never condition on a launch code, desired phase or held observation."""
    offset, inverse, target = design
    launch = inverse @ (np.ravel(early) - offset)
    signed = target[:, 2:] @ launch[1:]
    return {
        "launch": launch.tolist(),
        "signed": signed.tolist(),
        "prediction": (target[:, 0] + target[:, 1:] @ launch).tolist(),
    }


def responses(case, peer):
    """Truth for the simulated banks only. Copy the launch or every layer."""

    def trial(theta, copied=False):
        return field_release.readings(
            case, theta, partner=peer, copied=copied, stops=HELD[-1]
        )

    rows = {name: trial(theta) for name, theta in PHASES.items()}
    rows["mixed"] = (rows["0"] + rows["pi"]) / 2
    rows["copied"] = trial(0, copied=True)
    return rows


def report():
    calibration, validation = map(
        np.random.default_rng, np.random.SeedSequence(SEED).spawn(2)
    )
    cases = []
    for case in field_sites.cases():
        branches = []
        for homes, degree, u in panel(case):
            i, j, k = homes
            design = model(u, homes)
            rows = {}
            for name, table in responses(case, j).items():
                source = table[EARLY, :][:, [i, j]].T
                early = calibration.binomial(TRIALS, source.clip(0, 1)) / TRIALS
                result = forecast(design, early)
                ideal = table[HELD, k]
                held = validation.binomial(TRIALS, ideal.clip(0, 1)) / TRIALS
                rows[name] = {
                    "early": early.tolist(),
                    "held": held.tolist(),
                    "ideal": ideal.tolist(),
                    **result,
                }
            branches.append(
                {
                    "neighbour": case["keys"][j],
                    "receiver": case["keys"][k],
                    "early": [[n * degree[h] for n in EARLY] for h in (i, j)],
                    "held": [n * degree[k] for n in HELD],
                    "rows": rows,
                }
            )
        cases.append({"tag": case["tag"], "branches": branches})
    return {
        "manifest": field_sites.stream.PIN,
        "trials": TRIALS,
        "seed": SEED,
        "early_lists": EARLY,
        "held_lists": HELD,
        "cases": cases,
    }


if __name__ == "__main__":
    print(json.dumps(report(), indent=2, allow_nan=False))
