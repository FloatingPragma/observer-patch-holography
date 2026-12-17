"""Two independent surveys, each on just one remote signed field channel.

An anonymous preparation chooses a localized launch uniformly. Only
directions with distinct endpoints can be read on a single shot. The
pair calibration and the interferometry use fresh tagged preparations.
"""

import json
from itertools import combinations, permutations
from math import sqrt

import networkx as nx
import numpy as np

from . import compass_map, home_atlas, journal_motion
from .home_clock import LOCAL
from .registration import HERE, digest

RAW = HERE / "wave_local.json"
N = 2**52
EPS = compass_map.TEP
D2 = 54 * 4 * EPS / 0.49
DG = 1.5 * D2


def key(a, b):
    return "".join(sorted([a, b]))


def line(pilots):
    names = {i + j: pilots[j] - pilots[i] for i, j in permutations(LOCAL, 2)}
    names["."] = 0
    levels = sorted(names.values())
    gap = min(np.diff(levels).tolist())
    if gap <= 6:
        raise ValueError("Overlapping oriented differences")
    return names, gap


def decode(levels, value, radius=3):
    matches = [k for k, d in levels.items() if abs(d - value) <= radius]
    if len(matches) != 1:
        raise ValueError("No unique signed transfer")
    return matches[0]


def counts(levels, rows):
    if any(n < 0 for _, n in rows) or sum(n for _, n in rows) != N:
        raise ValueError("Incomplete detector table")
    out = {}
    for b, n in rows:
        tag = decode(levels, b)
        out[tag] = out.get(tag, 0) + n
    return out


def support(levels, rows):
    p = np.zeros((9, 9))
    for m, n in counts(levels, rows).items():
        if m == ".":
            continue
        i, j = map(LOCAL.index, m)
        p[j, i] = 9 * n / N
    p += np.diag(1 - p.sum(axis=0))
    assert p.min() >= 0 and np.min(abs(p - 0.01)) > 72 * EPS
    g, d = journal_motion.order(np.sqrt(p))
    t = str.maketrans(journal_motion.M, LOCAL)
    return (
        p,
        nx.relabel_nodes(g, {i: i.translate(t) for i in g}),
        nx.relabel_nodes(d, {e: e.translate(t) for e in d}),
    )


def responses(levels, rows):
    moves = []
    hits = []
    for trial in rows:
        r = counts(levels, trial)
        (m,) = set(r) - {"."}
        moves.append(m)
        hits.append(r[m] / N)
    if len(set(moves)) != 1:
        raise ValueError("Splitter changed in one calibration")
    return key(*moves[0]), np.array(hits)


def clocks(levels, bank):
    table = {}
    for rows in bank:
        edge, q = responses(levels, rows)
        report = compass_map.clock(q * compass_map.NC)
        x, y, _ = q
        d = y - 2 * x * (1 - x)
        assert d > 0.49 and edge not in table
        table[edge] = {**report, "cross": x, "double": y, "gain": d}
    return table


def square(levels, table, rows):
    edge, p = responses(levels, rows)
    a = table[edge]
    x = a["cross"]
    f = (p - 2 * x * (1 - x)) / a["gain"]
    assert abs(f[0] - 1) < 4 * EPS / 0.49 and abs(f).max() < 1 + 4 * EPS / 0.49
    theta = np.pi * np.arange(12) / 6
    w = (
        sum(2 * i * i * np.cos(i * theta) for i in range(1, 6)) + 36 * np.cos(6 * theta)
    ) / 8
    return float(w @ f)


def survey(g, measured):
    root = LOCAL[0]
    base = sorted(g[root])
    assert len(base) == 3

    def d(i, j):
        return 0 if i == j else measured[key(i, j)]

    cols = np.array(
        [[(d(i, root) + d(j, root) - d(i, j)) / 2 for j in LOCAL] for i in base]
    )
    G = cols[:, [LOCAL.index(i) for i in base]]
    least = np.linalg.eigvalsh(G)[0]
    assert least - 3 * DG > 0.105
    coeff = np.linalg.solve(G, cols).T
    bound = (sqrt(3) + 3 * np.linalg.norm(coeff, axis=1)) * DG / (least - 3 * DG)
    words = np.rint(coeff).astype(int)
    assert np.all(np.linalg.norm(coeff - words, axis=1) < bound) and max(bound) < 0.02
    coords = words @ np.linalg.cholesky(G)
    squares = {}
    errors = {}
    for i, j in combinations(LOCAL, 2):
        u, v = map(LOCAL.index, [i, j])
        t = i + j
        squares[t] = float(np.sum((coords[u] - coords[v]) ** 2))
        errors[t] = 3 * DG * np.sum((words[u] - words[v]) ** 2)
        if t in measured:
            assert abs(squares[t] - measured[t]) < D2 + errors[t]
    return {
        "base": base,
        "gram": G.tolist(),
        "least": least,
        "word_error": max(bound),
        "words": words.tolist(),
        "sites": coords.tolist(),
        "squares": squares,
        "errors": errors,
        "held": sorted(set(squares) - set(measured)),
    }


def routes(order, table, sites):
    x = np.array(sites)

    def extend(start, at, order, active, history, prob):
        if not order:
            yield (
                start + at,
                {"active": active, "history": history, "probability": prob},
            )
            return
        e = order[0]
        rest = order[1:]
        if at not in e:
            yield from extend(start, at, rest, active, history, prob)
            return
        flip = e.replace(at, "")
        p = table[e]["cross"]
        for dest, q in [(at, 1 - p), (flip, p)]:
            yield from extend(start, dest, rest, active + [e], history + dest, prob * q)

    out = {}
    schedule = list(nx.topological_sort(order))
    for i in LOCAL:
        for pair, path in extend(i, i, schedule, [], i, 1.0):
            assert pair not in out
            dt = np.array([table[e]["interval"] for e in path["active"]])
            steps = np.diff(x[[LOCAL.index(a) for a in path["history"]]], axis=0)
            out[pair] = {
                **path,
                "elapsed": sum(dt),
                "velocity": (steps / dt[:, None]).tolist(),
            }
    return out


def inverse(record):
    levels, gap = line(record["pilots"])
    p, g, order = support(levels, record["anonymous"])
    table = clocks(levels, record["calibration"])
    assert set(order) == set(table)
    measured = {k: square(levels, table, r) for k, r in record["paths"].items()}
    geo = survey(g, measured)
    paths = routes(order, table, geo["sites"])
    residual = []
    for i, a in enumerate(LOCAL):
        for j, b in enumerate(LOCAL):
            if a + b in paths:
                r = paths[a + b]
                err = abs(r["probability"] - p[j, i])
                assert err < (len(r["active"]) + (72 if i == j else 9)) * EPS
                residual.append(err)
            else:
                assert p[j, i] == 0
    return {
        "levels": levels,
        "gap": gap,
        "transfer": p.tolist(),
        "max_transfer_gap": max(residual),
        "order": sorted(list(pair) for pair in order.edges),
        "clocks": table,
        "measured": measured,
        **geo,
        "paths": paths,
    }


def align(a, b):
    idx, ambiguous, g = home_atlas.identify(a, b)
    names = "".join(LOCAL[i] for i in idx)
    tr = str.maketrans(LOCAL, names)
    x = np.array(a["sites"])
    y = np.array(b["sites"])[idx]
    base = [LOCAL.index(i) for i in sorted(g[LOCAL[0]])]
    u, _, w = np.linalg.svd((y[base] - y[0]).T @ (x[base] - x[0]))
    r = u @ w
    shift = x[0] - y[0] @ r
    sq = max(
        abs(a["squares"][k] - b["squares"][key(*k.translate(tr))]) for k in a["squares"]
    )
    dv = dt = 0.0
    for tag, first in a["paths"].items():
        second = b["paths"][tag.translate(tr)]
        assert first["history"].translate(tr) == second["history"]
        assert [key(*e.translate(tr)) for e in first["active"]] == second["active"]
        dv = max(
            dv,
            home_atlas.gaps(
                np.array(first["velocity"]), np.array(second["velocity"]) @ r
            ),
        )
        dt = max(dt, abs(first["elapsed"] - second["elapsed"]))
    all_clocks = [clock for m in (a, b) for clock in m["clocks"].values()]
    lower = max(c["bounds"][0] for c in all_clocks)
    upper = min(c["bounds"][1] for c in all_clocks)
    assert lower < upper
    return {
        "match": names,
        "disagreements": ambiguous,
        "orientation": r.tolist(),
        "origin": shift.tolist(),
        "position_gap": home_atlas.gaps(x, y @ r + shift),
        "square_gap": sq,
        "velocity_gap": dv,
        "elapsed_gap": dt,
        "common_active_interval": [lower, upper],
    }


def make():
    data = json.loads(RAW.read_bytes())
    assert data["trials"] == N and data["bin_scale"] == 10**6
    labs = {k: inverse(v) for k, v in data["receivers"].items()}
    return {
        "manifest_sha256": data["manifest_sha256"],
        "input": digest(RAW),
        "square_bound": D2,
        "receivers": labs,
        "agreement": align(labs["A"], labs["B"]),
    }


if __name__ == "__main__":
    print(json.dumps(make(), separators=(",", ":")))
