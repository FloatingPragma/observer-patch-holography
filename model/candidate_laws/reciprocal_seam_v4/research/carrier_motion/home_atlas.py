"""Compare two local reconstructions before seeing the other instruments.

Each receiver sees its own pilots, its own detector counts and its own
stock and magnetic survey. Only the join reads the two reports together.
"""

import json
from itertools import pairwise
from math import sqrt

import networkx as nx
import numpy as np

from . import home_clock, home_return, journal_motion
from .home_clock import LOCAL
from .home_return import gram
from .registration import HERE, digest

PREDICT = [6, 13, 27, 31, 37]
END = max(PREDICT) + 1
RADIUS = 5.5e-9
ALPHA = LOCAL[0]


def positions(field, g):
    # The survey routine uses fixed indices M for the nine slots.
    # Here they are placeholders, in each receiver's private order.
    keys = journal_motion.M
    rename = str.maketrans(LOCAL, keys)
    tmp = {k: {s.translate(rename): v for s, v in field[k].items()} for k in field}
    survey = journal_motion.survey(keys[0], tmp, g)
    return np.array(survey["positions"]), np.array(survey["words"])


def solve(pilot, plan, counts, shots):
    r, bound, f, proof = home_return.reconstruct(pilot)
    labels, mat, offset = home_return.design(r, plan["turns"])
    keep = [j for j in range(81) if j != plan["omit"]]
    assert [labels[j] for j in keep] == plan["questions"]
    least = np.linalg.svd(mat[keep], compute_uv=False)[-1]
    assert least > 0.0077
    delta = np.max(np.linalg.norm(bound, axis=1))
    row_error = 5 * delta + 2 * delta**2 + 4 * proof["cosine_bound"]
    err = sqrt(80) * (RADIUS + row_error * (2 + row_error)) / least
    a = np.stack(list(gram()))
    mixed = {}
    for tag, raw in counts.items():
        coeff = np.linalg.solve(mat[keep], np.array(raw) / shots - offset[keep])
        mixed[tag] = np.eye(9) / 9 + np.einsum("k,kij->ij", coeff, a)
    return f, mixed, proof["return_bound"], err


def mass(f, h):
    out = []
    for _ in range(END + 1):
        out.append(h.diagonal().real.copy())
        h = f @ h @ f.conj().T
    return np.stack(out)


def independent(pilot, plan, counts, shots):
    f, bank, ef, eh = solve(pilot, plan, counts, shots)
    assert np.min(abs(abs(f) - 0.1)) > 0.07
    g, order = journal_motion.order(f)
    xyz, words = positions(pilot["field"], g)
    rename = str.maketrans(journal_motion.M, LOCAL)
    graph = nx.relabel_nodes(g, {k: k.translate(rename) for k in g})
    deps = nx.relabel_nodes(order, {k: k.translate(rename) for k in order})
    clock = home_clock.measure(graph, f, ef, pilot)
    period = clock["interval"] * clock["degree"]
    forecasts = {}
    for tag, h in bank.items():
        p = mass(f, h)
        means = p @ xyz
        forecasts[tag] = {
            "frequency": p.tolist(),
            "mean": means.tolist(),
            "velocity": (np.diff(means, axis=0) / period).tolist(),
        }
    return {
        "probability_error": (1 + ef) ** (2 * END) * (1 + eh) - 1,
        "input_error": eh,
        "clock": clock,
        "sites": xyz.tolist(),
        "words": words.tolist(),
        "active_per_return": period,
        "order": sorted([list(e) for e in deps.edges()]),
        "transfer": (abs(f) ** 2).tolist(),
        "forecast": forecasts,
    }


def identify(a, b):
    def graph(w):
        g = nx.Graph()
        g.add_nodes_from(LOCAL)
        for i, j in np.argwhere(w & w.T):
            if i < j:
                g.add_edge(LOCAL[i], LOCAL[j])
        return g

    x, y = (np.array(rec["transfer"]) > 0.01 for rec in (a, b))
    g, h = graph(x), graph(y)
    alternatives = []
    for match in nx.isomorphism.GraphMatcher(g, h).isomorphisms_iter():
        idx = [LOCAL.index(match[i]) for i in LOCAL]
        alternatives.append((idx, int(np.sum(x != y[np.ix_(idx, idx)]))))
    ok = [i for i, n in alternatives if not n]
    if len(ok) != 1:
        raise ValueError("No unique correspondence of private station names")
    return ok[0], sorted(n for _, n in alternatives), g


def route(report, start, stop):
    edges = nx.DiGraph()
    edges.add_edges_from(report["order"])
    path = nx.shortest_path(nx.Graph([tuple(k) for k in edges]), start, stop)
    xyz = np.array(report["sites"])
    steps = np.diff(xyz[[LOCAL.index(i) for i in path]], axis=0)
    visits = []
    for i, j in pairwise(path):
        (cross,) = [e for e in edges if set(e) == {i, j}]
        local = sorted(
            [e for e in edges if i in e], key=lambda e: len(nx.ancestors(edges, e))
        )
        incoming = visits[-1] if visits else None
        visits.extend(
            local[local.index(incoming) + 1 if incoming else 0 : local.index(cross) + 1]
        )
        assert visits[-1] == cross and (
            incoming is None or nx.has_path(edges, incoming, cross)
        )
    # Final stop is a leaf. Include the retentions required before departure.
    assert sum(stop in e for e in edges) == 1
    x = report["clock"]["transfer"]
    v = steps / report["clock"]["interval"]
    return {
        "path": "".join(path),
        "encounters": visits,
        "probability": x ** len(steps) * (1 - x) ** (len(visits) - len(steps)),
        "steps": steps.tolist(),
        "velocity": v.tolist(),
        "least": np.linalg.svd(steps, compute_uv=False)[-1],
    }


def gaps(a, b):
    return np.linalg.norm(a - b, axis=1).max()


def compare(a, b):
    idx, ambiguous, g = identify(a, b)
    match = "".join(LOCAL[i] for i in idx)
    assert match[LOCAL.index(a["clock"]["outlet"])] == b["clock"]["outlet"]
    x = np.array(a["sites"])
    y = np.array(b["sites"])[idx]
    anchors = sorted(LOCAL.index(i) for i in g[ALPHA])
    u, s, w = np.linalg.svd((y[anchors] - y[0]).T @ (x[anchors] - x[0]))
    assert s[-1] > 0.105
    r = u @ w
    shift = x[0] - y[0] @ r
    ratio = b["active_per_return"] / a["active_per_return"]
    test = np.array(b["forecast"]["0"]["frequency"])[0, idx]
    ages = abs(np.array(a["forecast"]["0"]["frequency"])[:7] - test).max(axis=1)
    total = a["probability_error"] + b["probability_error"]
    if (ages <= total).sum() != 1:
        raise ValueError("Ambiguous or inconsistent registration event")
    lag = int(np.argmin(ages))
    paired = {}
    for name, rec in a["forecast"].items():
        other = b["forecast"][name]
        p = np.array(rec["frequency"])[lag:]
        q = np.array(other["frequency"])[: len(p), idx]
        paired[name] = {
            "frequency_gap": abs(p - q).max(),
            "position_gap": gaps(
                np.array(rec["mean"])[lag:],
                np.array(other["mean"])[: len(p)] @ r + shift,
            ),
            "velocity_gap": gaps(
                np.array(rec["velocity"])[lag:],
                np.array(other["velocity"])[: len(p) - 1] @ r * ratio,
            ),
        }
    first = route(a, ALPHA, LOCAL[idx.index(0)])
    second = route(b, match[0], ALPHA)
    assert first["path"].translate(str.maketrans(LOCAL, match)) == second["path"]
    return {
        "matches": match,
        "directed_disagreements": ambiguous,
        "anchors": anchors,
        "orientation": r.tolist(),
        "origin": shift.tolist(),
        "station_gap": gaps(x, y @ r + shift),
        "lags": ages.tolist(),
        "delay": lag,
        "clock_ratio": ratio,
        "comparisons": paired,
        "passage": [first, second],
        "passage_velocity_gap": gaps(
            np.array(first["velocity"]), np.array(second["velocity"]) @ r
        ),
    }


def make():
    files = [
        HERE / (name + ".json")
        for name in ("home_replies", "home_return", "home_unknown")
    ]
    calibration, plan, unknown = [json.loads(p.read_bytes()) for p in files]
    assert len({d["manifest_sha256"] for d in (calibration, plan, unknown)}) == 1
    assert plan["input"] == digest(files[0]) and unknown["plan"] == digest(files[1])
    assert unknown["shots"] == 2**60
    labs = {
        t: independent(
            calibration["receivers"][t],
            plan["receivers"][t],
            unknown["receivers"][t],
            unknown["shots"],
        )
        for t in "AB"
    }
    return {
        "manifest_sha256": calibration["manifest_sha256"],
        "inputs": {p.name: digest(p) for p in files},
        "checks": PREDICT,
        "receivers": labs,
        "agreement": compare(labs["A"], labs["B"]),
    }


if __name__ == "__main__":
    print(json.dumps(make(), separators=(",", ":")))
