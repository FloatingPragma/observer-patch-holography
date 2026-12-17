"""Recover the release tree and 51 distances from anonymous electric responses."""

import json
from itertools import combinations, product
from math import log, sqrt

import networkx as nx
import numpy as np

from . import rail_light
from .registration import HERE, digest
from .seven_light import read

SEED = 202612161603
C = 1 / sqrt(5)
LABEL = "GABCDEHJKLF"


def acquire(seed=SEED):
    # Integral prompt samples, before any material positions are opened.
    raw, K, A, dep, U, _ = rail_light.window()
    P = U @ K
    used = P.any(axis=0)
    assert dep[used].max() <= 1 and not (2 % A[used]).any()
    S = (P * (2 // A)) @ P.T
    rng = np.random.default_rng(seed)
    homes = rng.permutation(11)
    slots = np.concatenate([3 * i + rng.permutation(3) for i in homes])
    return raw, homes, slots, S[np.ix_(slots, slots)]


def recover(S, root):
    # This interface has no home IDs, cyclic slot order or port labels.
    diag = np.diag(S)
    Z = diag[:, None] * diag[None, :]
    R = np.divide(S * S.T, Z, out=np.zeros_like(S, dtype=float), where=Z != 0)
    pairs = [
        (i, j)
        for i, j in combinations(range(33), 2)
        if i // 3 != j // 3 and S[i, j] < 0 and R[i, j] > 0.75
    ]
    if len(pairs) != 11:
        raise ValueError("Opposite matches changed")
    answers = []
    for assignment in combinations(pairs, 10):
        if len({q for row in assignment for q in row}) != 20:
            continue
        T = nx.Graph()
        T.add_nodes_from(range(11))
        local = {}
        for a, b in assignment:
            i, j = a // 3, b // 3
            T.add_edge(i, j)
            local[i, j] = a
            local[j, i] = b
        if nx.is_tree(T):
            answers.append((T, local))
    if len(answers) != 1:
        raise ValueError("Connected matching ambiguous")
    T, local = answers[0]
    edges = list(nx.bfs_edges(T, root, sort_neighbors=sorted))

    def eid(i, j):
        return edges.index((i, j) if (i, j) in edges else (j, i))

    # Interior bonds have two extensions. Select one electric bit at each.
    tests = []
    for i, j in edges:
        if min(T.degree[i], T.degree[j]) < 2:
            continue
        if T.degree[i] == 2:
            i, j = j, i
        others = sorted(set(T[i]) - {j})
        x = others[0]
        y = min(set(T[j]) - {i})
        if T.degree[j] == 2:
            scores = [R[local[i, j], local[i, h]] for h in others]
            if abs(scores[0] - scores[1]) < 0.1:
                raise ValueError("Missing turn contrast")
            equal = scores[0] < scores[1]
        else:
            first = [local[i, t] for t in others]
            second = [local[j, t] for t in sorted(set(T[j]) - {i})]
            dark = R[np.ix_(first, second)] < 0.04
            if not (all(dark.sum(axis=0) == 1) and all(dark.sum(axis=1) == 1)):
                raise ValueError("Transverse assignment ambiguous")
            equal = bool(dark[0, 0])
        tests.append((eid(x, i), eid(j, y), bool(equal)))
    assert len(tests) == 4
    # Quotient the global permutation of the three contact classes.
    base = next(i for i in T if T.degree[i] == 3)
    star = [[eid(i, j) for j in T[i]] for i in range(11)]
    gauge = star[base]
    rest = [q for q in range(10) if q not in gauge]
    table = {}
    for values in product(range(3), repeat=len(rest)):
        code = dict(zip(gauge + rest, (0, 1, 2) + values, strict=True))
        if any(len({code[q] for q in row}) != len(row) for row in star):
            continue
        signature = tuple(code[i] == code[j] for i, j, _ in tests)
        assert signature not in table
        table[signature] = [code[q] for q in range(10)]
    assert len(table) == 16
    signature = tuple(t for _, _, t in tests)
    path = np.zeros((11, 10), int)
    for k, (a, b) in enumerate(edges):
        path[b] = path[a]
        path[b, k] = 1
    (mid,) = (i for i in T if T.degree[i] == 2)
    near = min(T[mid], key=lambda h: path[h].sum())
    (leaf,) = (j for j in T[near] if T.degree[j] == 1)
    return edges, local, path, table[signature], eid(near, leaf), tests


def lengths(path, code, special):
    # Integer coefficient pairs of 1 and the independent angular calibration.
    levels = np.array([path[path[:, i] == 1].sum(axis=1).min() for i in range(10)])
    same = levels[:, None] % 2 == levels[None, :] % 2
    cls = np.array(code)
    equal = cls[:, None] == cls[None, :]
    exceptional = equal & ~same & (cls[:, None] == special)
    x = np.where(equal, np.where(same, 1, np.where(exceptional, 0, -1)), 0)
    y = np.where(equal, -exceptional.astype(int), np.where(same, -1, 1))

    def distances(G):
        J = path @ G @ path.T
        return J.diagonal()[:, None] + J.diagonal()[None, :] - 2 * J

    return np.stack([distances(x), distances(y)], axis=-1)


def calibration(raw, edge):
    # Only analyzer 4 at both ends of one selected contact.
    totals = []
    for panel in raw["panels"].values():
        _, plus, minus, other = panel["trits"][edge][4]
        n = plus + minus + other
        mean = (plus - minus) / n
        eps = sqrt(2 * log(4 / 0.0005) / n) + 1e-10
        assert mean + eps < 0 and abs(mean + C) < eps
        totals.append([mean, eps])
    return totals


def reverse_probes(slots, raw):
    # At both launches read all anonymous slots. No branch order enters.
    _, K, A, dep, U, _ = rail_light.window()
    chart = read("strand_chart")
    adj = {a: r[:3] for a, *r in chart["cases"]["second"]["rows"]}
    cells = rail_light.light.dial_field.rings(
        chart["cases"]["second"]["guide"], adj.__getitem__, chart["depth"]
    )
    links = sorted({e for _, _, c in cells for e in c})
    result = {}
    for name, row in raw["panels"].items():
        a, b = row["tap"]
        e = links.index(tuple(sorted((a, b))))
        assert dep[K[e] != 0].max() <= 3
        phi = K[e].astype(float) * (-1 if a < b else 1) / 3
        E = np.zeros(len(K))
        store = []
        for _ in range(3):
            phi = phi - (K.T @ E) / 3
            E = E + K @ (phi / A) / 3
            store.append(np.rint(raw["den"] * (U[slots] @ E)).astype(int))
        result[name] = np.array(store)
    return result


def counts(path, report, pilot):
    # The slots are selected using the reconstructed matching and root.
    z = -path @ pilot.sum(axis=0)
    error = (3 * path.sum(axis=1) + 1) / 2
    gap = abs(z[:, None] - z[None, :]) - error[:, None] - error[None, :]
    margin = float(gap[np.triu_indices(11, 1)].min())
    assert margin > 0
    t = np.zeros((11, 11), int)
    for n, row in enumerate(report["trials"]):
        for w, k in row:
            j = np.flatnonzero(abs(w - z) <= error).item()
            t[n, j] += k
    return t, margin


def make(seed=SEED):
    raw, homes, slots, S = acquire(seed)
    root = np.flatnonzero(homes == 0).item()
    edges, local, path, code, key, tests = recover(S, root)
    unshuffle = np.argsort(homes)
    all_ranges = np.array(
        [lengths(path, code, g)[unshuffle][:, unshuffle] for g in range(3)]
    )
    changed = np.any(np.ptp(all_ranges, axis=0) != 0, axis=2)
    uncertain = [
        LABEL[i] + LABEL[j] for i, j in combinations(range(11), 2) if changed[i, j]
    ]
    assert uncertain == ["JK", "JL", "KF", "LF"]
    assert len({D.tobytes() for D in all_ranges}) == 2
    # Verify the root invariant before opening any polarization data.
    assert not changed[0].any()
    radial = all_ranges[0, 0] @ np.array([1, C])
    volume = (1 + C) * sqrt(1 - 2 * C) / 6
    for cand in all_ranges:
        D = cand @ np.array([1, C])
        M = (D[:, 0, None] + D[None, 0, :] - D) / 2
        assert np.linalg.matrix_rank(M, tol=1e-11) == 3
        assert (
            abs(np.linalg.det(M[np.ix_([2, 1, 7], [2, 1, 7])]) - (6 * volume) ** 2)
            < 1e-12
        )
    pilots = reverse_probes(slots, raw)
    take = [local[i, j] for i, j in edges]
    info = {}
    epsilon = max(radial) * sqrt(log(44 / 0.0005) / (2 * raw["shots"]))
    for name, panel in raw["panels"].items():
        t, margin = counts(path, panel, pilots[name][:, take])
        p = t[:, unshuffle] / raw["shots"]
        assert np.all(p.sum(axis=1) == 1)
        info[name] = {
            "minimum_bin_gap": margin,
            "frequencies": p.tolist(),
            "mean_square_range": (p @ radial).tolist(),
        }
    assert (
        np.max(abs(np.diff([v["mean_square_range"] for v in info.values()], axis=0)))
        < 2 * epsilon
    )
    # Only the selected branch and the verification step require registering
    # the anonymous survey to the panel acquisition.
    ids = raw["guide"]
    chart = read("strand_chart")
    adj = {a: r[:3] for a, *r in chart["cases"]["second"]["rows"]}
    banks = [3 * i + adj[ids[i]].index(ids[j]) for i, j, *_ in raw["edges"]]
    columns = [banks.index(slots[local[i, j]]) for i, j in edges]
    for name, panel in raw["panels"].items():
        np.testing.assert_array_equal(
            np.array(panel["pilot"])[:, columns], pilots[name][:, take]
        )
    g = code[key]
    check = calibration(raw, columns[key])
    determined = all_ranges[g] @ np.array([1, C])
    # Open the independent motion receipt only for verification.
    reference = read("rail_motion")
    assert reference["guide"] == ids and reference["labels"] == LABEL
    for name, row in reference["panels"].items():
        X = np.array(row["positions"])
        np.testing.assert_allclose(
            ((X[:, None] - X[None, :]) ** 2).sum(axis=2), determined, rtol=0, atol=2e-13
        )
        np.testing.assert_array_equal(info[name]["frequencies"], row["probabilities"])
    return {
        "source": reference["source"],
        "inputs": {
            name: digest(HERE / name)
            for name in ["rail_signals.json", "strand_chart.json"]
        },
        "seed": seed,
        "root": int(root),
        "prompt_sixths": S.tolist(),
        "reverse": {name: p.tolist() for name, p in pilots.items()},
        "edges": edges,
        "classes": code,
        "turns": tests,
        "labels": LABEL,
        "opened_order": "".join(LABEL[i] for i in homes),
        "alternatives": all_ranges.tolist(),
        "unresolved": uncertain,
        "radial_squared": radial.tolist(),
        "volume": volume,
        "readers": info,
        "mean_square_allowance": epsilon,
        "extra_contact_index": key,
        "extra_probe_4": check,
        "resolved_squared": determined.tolist(),
    }


if __name__ == "__main__":
    print(json.dumps(make(), indent=1, allow_nan=False))
