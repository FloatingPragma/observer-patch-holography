"""Can two local changes of reference close the K to L route?

Run with --verify-mount to check the twelve bounded priority and port rows.
No evolution takes place on a graph with a cycle.
"""

import argparse
import json
from collections import deque
from itertools import product
from math import log, sqrt

import numpy as np

from ...dynamics import Sector
from . import flight, strand_motion
from .registration import HERE, digest

NAMES = "GABCDEHJKLFM"
M = 1597177785
FILES = ("strand_chart.json", "rail_signals.json")
SHOTS = 2**24
SEED = 202612161605
C = 1 / sqrt(5)
TRIALS = {"west": ("GABCDEJKM", "J", "B", 0, 9), "east": ("ABCDEHLFM", "L", "E", 2, 14)}
EXTRA = [(8, 11, 3, 0, 45), (9, 11, 1, 2, 25)]
RISK = 0.0005


def inputs(verify_mount=False):
    chart, rail = [json.loads((HERE / f).read_bytes()) for f in FILES]
    assert rail["chart"] == digest(HERE / FILES[0])
    source = {k: rail[k] for k in ("run", "release", "manifest_sha256", "seed")}
    assert all(chart[k] == v for k, v in source.items())
    source["inputs"] = {f: digest(HERE / f) for f in FILES}
    owner = dict(zip(NAMES, [*rail["guide"], M], strict=True))
    near = {a: r[:3] for a, *r in chart["cases"]["second"]["rows"]}
    ports = {a: r[3:] for a, *r in chart["cases"]["second"]["rows"]}
    edges = {}
    for i, j, p, q, r in rail["edges"] + EXTRA:
        a, b = NAMES[i], NAMES[j]
        for x, y, u in ((a, b, p), (b, a, q)):
            assert ports[owner[x]][near[owner[x]].index(owner[y])] == u
        assert r > 0
        edges[a + b] = (p, q, r)
    assert {a + b for a in owner for b in owner if owner[b] in near[owner[a]]} == set(
        edges
    ) | {e[::-1] for e in edges}
    if verify_mount:
        check_patch(source, chart, owner, edges)
    return source, owner, edges, near, ports


def check_patch(source, chart, owner, edges):
    from . import opening

    root = opening.slice.BASE / source["run"]
    assert digest(root / "manifest.json") == source["manifest_sha256"]
    meta = json.loads((root / "manifest.json").read_bytes())

    def read(name, dtype, width=None):
        key = "material/" + name
        f = meta["files"][source["run"] + "/" + key]
        assert f["sha256"] == chart["hashes"][key]
        assert f["bytes"] == (root / key).stat().st_size
        shape = (meta["owners"], width) if width else (meta["owners"],)
        return np.memmap(root / key, mode="r", dtype=dtype, shape=shape)

    keys = read("keys.u64", "<u8")
    index = {a: int(np.searchsorted(keys, i)) for a, i in owner.items()}
    assert all(keys[index[a]] == i for a, i in owner.items())
    adjacent = read("neighbors.u32", "<u4", 3)
    ports = read("ports.u8", "u1", 3)
    records = read("rows.u8", "u1", 48)
    for (a, b), (p, q, r) in edges.items():
        for x, y, t in [(a, b, p), (b, a, q)]:
            i = index[x]
            k = int(np.flatnonzero(adjacent[i] == index[y]).item())
            assert ports[i, k] == t and records[i, 7] & (1 << k)
            assert int.from_bytes(records[i, 8 + 2 * k : 10 + 2 * k], "little") == r


def trial(owner, edges, spec, rng):
    nodes, root, centre, first, last = spec
    local = [e for e in edges if set(e) <= set(nodes)]
    local.sort(key=lambda e: edges[e][-1])
    assert len(local) == len(nodes) - 1
    pairs = [(owner[a], owner[b]) for a, b in local]
    amplitudes = []
    for t in (1, 2, 3):
        sect = Sector(
            pairs, {owner[a]: t * int(a == root) for a in nodes}, [0] * len(pairs)
        )
        assert sum(map(abs, sect.exterior)) == 1
        ix = [
            next(
                i
                for i, w in enumerate(sect.words)
                if w[sect.owners.index(owner[a])] == t
            )
            for a in nodes
        ]
        U = strand_motion.unitary(sect)[np.ix_(ix, ix)]
        T = np.array(
            [
                np.linalg.matrix_power(U, k)[:, nodes.index(root)]
                for k in range(first, last + 1)
            ]
        )
        np.testing.assert_allclose(
            T[-1], sect.evolve(last * len(sect.layers))[ix], atol=1e-14
        )
        amplitudes.append(T)
    np.testing.assert_allclose(amplitudes[0], amplitudes[1], atol=1e-14)
    np.testing.assert_allclose(amplitudes[0], amplitudes[2], atol=1e-14)
    arrival = (abs(amplitudes[0]) ** 2).mean(axis=0)
    V = flight.spectrum()
    records = {}
    # One polarizer at the departure holder of each directed contact.
    # The charge label is inert on the tree. Retain the miss outcome.
    for a, b in local:
        for x, y, p in [(a, b, edges[a + b][0]), (b, a, edges[a + b][1])]:
            m = arrival[nodes.index(x)]
            plus = m * np.einsum("nij,ji->n", V, V[p]).real
            minus = m * np.einsum("nij,ji->n", V, V[p].conj()).real
            rates = np.stack(
                [np.full(12, 1 - m), plus, minus, m - plus - minus], axis=1
            )
            assert rates.min() > -1e-12
            records[x + y] = [
                rng.multinomial(SHOTS, r / r.sum()).tolist() for r in rates.clip(0, 1)
            ]
    return {
        "nodes": nodes,
        "launch": root,
        "calibration_star": centre,
        "uniform_return_range": [first, last],
        "priority_order": local,
        "layers": [list(x) for x in sect.layers],
        "trits": records,
    }


def read(records):
    # The angular ruler's discrete signed alphabet is an input.
    table = {}
    worst = 0.0
    hits = SHOTS
    for e, bins in records.items():
        t = np.asarray(bins)
        assert (t.sum(axis=1) == SHOTS).all()
        n = t[:, 1:].sum(axis=1)
        hits = min(hits, int(n.min()))
        err = np.sqrt(2 * log(2 * 384 / RISK) / n)
        v = (t[:, 1] - t[:, 2]) / n
        alpha = np.array([-1, -C, C, 1])
        delta = np.abs(v[:, None] - alpha)
        assert ((delta <= err[:, None]).sum(axis=1) == 1).all()
        worst = max(worst, float(err.max()))
        table[e] = alpha[delta.argmin(axis=1)] / 2
    return table, hits, worst


def transport(raw, star):
    rows = [e for e in raw if e[0] == star]
    A = np.stack([raw[e] for e in rows])
    B = -np.stack([raw[e[::-1]] for e in rows])
    assert A.shape == (3, 12) and np.linalg.matrix_rank(A, tol=1e-10) == 3
    np.testing.assert_allclose(A @ A.T, B @ B.T, atol=1e-12)
    # The single observed mismatch defines the reflected normal.
    gap = A - B
    mismatch = np.flatnonzero(np.linalg.norm(gap, axis=1) > 1e-10)
    assert len(mismatch) == 1
    r = gap[mismatch.item()]
    R = np.eye(12) - 2 * np.outer(r, r) / (r @ r)
    np.testing.assert_allclose(A @ R, B, atol=1e-12)
    return R


def parities(raw):
    parity = {"B": 0}
    while len(parity) < len({a for a, b in raw}):
        before = len(parity)
        for a, b in raw:
            if a in parity:
                parity[b] = 1 - parity[a]
        assert len(parity) > before
    assert all(parity[a] != parity[b] for a, b in raw)
    return parity


def vector_sum(raw, root, closed=True):
    pos = {root: np.zeros_like(next(iter(raw.values())))}
    todo = deque([root])
    while todo:
        h = todo.popleft()
        for (a, b), v in raw.items():
            if a != h:
                continue
            x = pos[a] + v
            if b not in pos:
                pos[b] = x
                todo.append(b)
            elif closed:
                np.testing.assert_allclose(pos[b], x, atol=1e-12)
    return pos


def local(obs):
    raw, n, eps = read(obs["trits"])
    R = transport(raw, obs["calibration_star"])
    parity = parities(raw)
    vec = {e: v @ R if parity[e[0]] else v for e, v in raw.items()}
    pos = vector_sum(vec, obs["launch"])
    pos = {a: x - pos["B"] for a, x in pos.items()}
    for a in pos:
        alt = vector_sum(vec, a)
        assert max(np.linalg.norm(alt[b] - pos[b] + pos[a]) for b in pos) < 1e-12
    uncorrected = vector_sum(raw, obs["launch"], False)
    uncorrected = {a: x - uncorrected["B"] for a, x in uncorrected.items()}
    obs.update(minimum_detected=n, maximum_radius=eps)
    return raw, R, pos, uncorrected


def chart(raw, edges, near, ports, owner):
    # A measured reference vector for every tested bearing.
    bearing = {}
    for e, (p, q, _) in edges.items():
        for directed, r in ((e, p), (e[::-1], q)):
            assert np.array_equal(bearing.setdefault(r, raw[directed]), raw[directed])
    xyz = np.array([bearing[j] for j in (0, 2, 8)])
    gram = xyz @ xyz.T
    np.testing.assert_allclose(gram, (1 + C) * np.eye(3) - C, atol=1e-12)
    # The only common calibration maps the other triad into the negatives.
    R = transport(raw, "B")
    for j, k in ((0, 3), (2, 1), (8, 10)):
        np.testing.assert_allclose(bearing[k] @ R, -bearing[j], atol=1e-12)
    out = {0: 0, 2: 1, 8: 2, 3: 0, 1: 1, 10: 2}
    step = {}
    counts = {}
    for a, ns in near.items():
        triad = set(ports[a])
        assert triad in ({0, 2, 8}, {3, 1, 10})
        for b, p in zip(ns, ports[a], strict=True):
            if b not in near:
                continue
            q = ports[b][near[b].index(a)]
            assert (p, q) in ((0, 3), (3, 0), (2, 1), (1, 2), (8, 10), (10, 8))
            counts[str(p) + "/" + str(q)] = counts.get(str(p) + "/" + str(q), 0) + 1
            sign = 1 if p in (0, 2, 8) else -1
            step[a, b] = sign * np.eye(3, dtype=int)[out[p]]
    # Integer BFS and an independent check on every edge.
    Z = vector_sum(step, owner["G"])
    assert set(Z) == {a for a, b in step}
    assert all(np.array_equal(Z[b] - Z[a], v) for (a, b), v in step.items())
    assert len(set(map(tuple, Z.values()))) == len(Z)
    assert {int(x.sum()) for x in Z.values()} == {0, 1}
    assert all(int(x.sum()) == int(1 in ports[a]) for a, x in Z.items())
    raw_points = np.array(list(Z.values())) @ xyz
    heights = [int(x[2]) for x in Z.values()]
    assert set(heights) == set(range(min(heights), max(heights) + 1))
    correction = (xyz[2] - xyz[2] @ R) / 2
    folded = raw_points + np.outer(np.abs(heights) - np.asarray(heights), correction)
    assert len({tuple(np.round(x, 10)) for x in folded}) == len(Z)
    F = dict(zip(Z, folded, strict=True))
    # Each local star, with a single frame per vertex, survives folding.
    for a in Z:
        e = [(a, b) for b in near[a] if b in Z]
        d = np.array([F[b] - F[a] for a, b in e])
        measured = np.array([bearing[ports[a][near[a].index(b)]] for a, b in e])
        assert (
            min(np.linalg.norm(d - measured), np.linalg.norm(d - measured @ R)) < 1e-10
        )
    pos = {a: Z[x] @ xyz for a, x in owner.items()}
    fold = {a: F[x] for a, x in owner.items()}
    return (
        {
            "vertex_count": len(Z),
            "edge_count": len(step) // 2,
            "independent_cycles": len(step) // 2 + 1 - len(Z),
            "unconnected_rows": sorted(set(near) - set(Z)),
            "directed_pairs": counts,
            "planes": [sum(int(x.sum() == i) for x in Z.values()) for i in (0, 1)],
            "side_index_range": [min(heights), max(heights)],
            "side_functions_up_to_normal_reversal": 2
            ** (max(heights) - min(heights) - 1),
            "holder_coordinates": {a: Z[x].tolist() for a, x in owner.items()},
        },
        pos,
        fold,
    )


def d2(pos, e):
    a, b = e
    v = pos[a] - pos[b]
    return float(v @ v)


def make(verify_mount=False):
    src, owner, edges, near, ports = inputs(verify_mount)
    rng = np.random.default_rng(SEED)
    teams = {h: trial(owner, edges, spec, rng) for h, spec in TRIALS.items()}
    (w, W, X, X0), (e, E, Y, Y0) = [local(obs) for obs in teams.values()]
    assert all(np.array_equal(w[j], e[j]) for j in w.keys() & e.keys())
    np.testing.assert_allclose(W, E, atol=1e-12)
    shared = sorted(set(X) & set(Y))
    assert shared == list("ABCDEM")
    for j in shared:
        np.testing.assert_allclose(X[j], Y[j], atol=1e-12)
    raw = {**w, **e}
    extended, canonical, folded = chart(raw, edges, near, ports, owner)
    for j, x in (X | Y).items():
        np.testing.assert_allclose(canonical[j] - canonical["B"], x, atol=1e-12)
    oriented = vector_sum(raw, "G", False)
    for j in canonical:
        np.testing.assert_allclose(folded[j], oriented[j], atol=1e-12)
    # A new choice of outward paths need not preserve the raw ranges.
    raw_change = d2(canonical, "JK") - d2(folded, "JK")
    assert abs(raw_change - 2 * (1 - C)) < 1e-12
    R = transport(raw, "B")
    parity = parities(raw)
    loop = ("BC", "CD", "DL", "LM", "MK", "KB")
    mismatch = sum(raw[k] for k in loop)
    assert abs(mismatch @ mismatch - 2 * (1 - C)) < 1e-12
    corrected = {k: v @ R if parity[k[0]] else v for k, v in raw.items()}
    assert np.linalg.norm(sum(corrected[k] for k in loop)) < 1e-12
    assert all(np.linalg.norm(X0[a] - Y0[a]) < 1e-12 for a in "ABCDE")
    assert abs(np.linalg.norm(X0["M"] - Y0["M"]) ** 2 - 2 * (1 - C)) < 1e-12
    controls = {}
    for key, u, v, slot in (("west", "AJ", "BK", 10), ("east", "DL", "EF", 8)):
        data = teams[key]["trits"]

        def contrast(d):
            _, a, b, c = d
            return (a - b) / (a + b + c)

        bare = contrast(data[u][slot])
        other = contrast(data[v][slot])
        assert bare == 1 and abs(other + C) < teams[key]["maximum_radius"]
        assert abs(raw[u] @ raw[v] + C) < 1e-12
        assert abs(corrected[u] @ corrected[v] + 1) < 1e-12
        assert abs(raw[u] @ R @ raw[u] - C) < 1e-12
        controls[key] = {
            "setting": slot,
            "directed_taps": [u, v],
            "delivered_same": bare,
            "delivered_other": other,
            "reflected_same_prediction": C,
            "common_transport_cross_angle": -1,
        }
    west_g = vector_sum(w, "G", False)
    assert abs(d2(west_g, "JK") - (3 + 6 * C)) < 1e-12
    assert abs(d2(X0, "JK") - (5 + 4 * C)) < 1e-12
    # Hold the two main directions fixed. Test every independent sign
    # assignment on the four offshoots, enforcing reversal on each.
    compatible = []
    for signs in product((-1, 1), repeat=4):
        test = corrected.copy()
        for k, sig in zip(("AJ", "BK", "DL", "EF"), signs, strict=True):
            test[k] = raw[k] if sig > 0 else raw[k] @ R
            test[k[::-1]] = -test[k]
        if np.linalg.norm(sum(test[k] for k in loop)) < 1e-12:
            compatible.append(list(signs))
    assert len(compatible) == 8 and all(s[1] == s[2] for s in compatible)

    def both(x, y):
        return [round(d2(v, "AM"), 12) for v in (x, y)]

    return {
        "source": src,
        "owners": owner,
        "registration": [[k, *v] for k, v in edges.items()],
        "scope": "2a to 2b. Two distinct one-charge tree preparations. Shared launcher settings and signed alphabet. One common orthogonal comparison is an extra condition.",
        "shots": SHOTS,
        "seed_counts": SEED,
        "risk": RISK,
        "teams": teams,
        "shared": shared,
        "cycle": list(loop),
        "uncorrected_cycle_squared": round(float(mismatch @ mismatch), 12),
        "common_AM_squared": both(X, Y),
        "raw_AM_squared": both(X0, Y0),
        "raw_shared_M_squared_mismatch": round(
            float(np.linalg.norm(X0["M"] - Y0["M"]) ** 2), 12
        ),
        "west_raw_JK_squared_reference_G_J": [
            round(d2(v, "JK"), 12) for v in (west_g, X0)
        ],
        "comparisons": controls,
        "common_JK_squared": round(d2(canonical, "JK"), 12),
        "folded_JK_squared": round(d2(folded, "JK"), 12),
        "compatible_JKLF": compatible,
        "conditional_patch": extended,
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--verify-mount", action="store_true")
    print(json.dumps(make(parser.parse_args().verify_mount), indent=2))
