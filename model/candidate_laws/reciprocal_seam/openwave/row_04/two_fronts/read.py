"""Infer the changing path from charge comparisons. Recheck the inference with local records."""

import argparse
from collections import Counter
from itertools import product
import json
import math
import numpy as np

from . import acquire as a

HERE = a.HERE


def panels(sample, source, rival=False):
    # Sharp spectator singles are held fixed. Include all background strict
    # contacts, without giving their pair labels to the terminal reader.
    home = dict(sample["opening"])
    if rival:
        home[a.EXAMPLE] = 0
    keys = sorted(home)
    endpoints = [[x, y] for _, x, y, *_ in sample["ledger"]]
    records = []
    laws = []
    for k in [0, 1]:
        w = {i: (0, 4, 6)[v] for i, v in home.items()}
        w[source] = 6 * k
        pairs = []
        for x, y in endpoints:
            moves = a.repair_terms(w[x], w[y])
            if len(moves) > 1:
                freq = Counter()
                for z in moves:
                    freq[z.left, z.right] += z.amplitude**2
                    assert a.Q[z.left] - a.Q[w[x]] == z.flux == a.Q[w[y]] - a.Q[z.right]
                assert set(freq) == {(4, 5), (5, 4)} and all(
                    2 * p == 1 for p in freq.values()
                )
                pairs.append((x, y))
            w[x], w[y] = moves[0].left, moves[0].right
        assert len({u for pair in pairs for u in pair}) == 2 * len(pairs)
        table = []
        for coins in product((4, 5), repeat=len(pairs)):
            for (x, y), s in zip(pairs, coins, strict=True):
                w[x], w[y] = s, 9 - s
            table.append([a.Q[w[i]] // 3 for i in keys])
        q = np.array(table, dtype=np.int64)
        assert set(np.unique(q)) <= {0, -1}
        # Signed stock readings in e. Column sums suffice for all means
        # and neighbour covariances on each opening independently.
        W = q.T @ q
        records.append(
            dict(
                n=len(table),
                sums=q.sum(0).tolist(),
                products=[
                    int(W[keys.index(x), keys.index(y)]) for x, y in sorted(endpoints)
                ],
            )
        )
        laws.append(q)
    return dict(owners=keys, contacts=sorted(endpoints), arms=records), laws


def recover(t):
    keys = t["owners"]
    contacts = [tuple(p) for p in t["contacts"]]
    if len(set(keys)) != len(keys) or len(set(contacts)) != len(contacts):
        raise ValueError("duplicate station")
    averages = []
    identified = []
    for b in t["arms"]:
        n = b["n"]
        means = dict(zip(keys, b["sums"], strict=True))
        if any(2 * z not in [0, -n, -2 * n] for z in means.values()):
            raise ValueError("uncalibrated charge")
        averages.append({i: 2 * z // n for i, z in means.items()})
        pairs = set()
        for (x, y), p in zip(contacts, b["products"], strict=True):
            score = 4 * (n * p - means[x] * means[y])
            if score not in [-n * n, 0]:
                raise ValueError("covariance")
            if score:
                if means[x] * 2 != -n or means[y] * 2 != -n:
                    raise ValueError("pair")
                pairs.add((x, y))
        if len(set(u for e in pairs for u in e)) != 2 * len(pairs):
            raise ValueError("reused")
        identified.append(pairs)
    lo, hi = averages
    delta = {i: hi[i] - lo[i] for i in keys if hi[i] != lo[i]}
    edges = identified[0] ^ identified[1]
    if not edges:
        if list(delta.values()) != [-2]:
            raise ValueError("no path")
        return list(delta), []
    if sorted(delta.values()) != [-1, -1]:
        raise ValueError("two ends")
    path = [min(delta)]
    arms = []
    while edges:
        incident = [edge for edge in edges if path[-1] in edge]
        if len(incident) != 1:
            raise ValueError("missing path")
        e = incident[0]
        edges.remove(e)
        path.append(sum(e) - path[-1])
        k = int(e in identified[1])
        if arms and k == arms[-1]:
            raise ValueError("repeated arm")
        arms.append(k)
    if path[-1] != max(delta):
        raise ValueError("wrong end")
    return path, arms


def distribution(keys, laws, path):
    if len(path) == 1:
        return None
    n = len(path) - 1
    # Integrate along the first j links from the path's smaller end:
    # linear ramp 1,...,1/j,0. Compare independent copies.
    rows = []
    for j in range(1, n + 1):
        hist = []
        for law in laws:
            s = law[:, [keys.index(k) for k in path[:j]]] @ np.arange(j, 0, -1)
            hist.append(Counter(map(int, s)))
        mass = Counter()
        for x, nx in hist[0].items():
            for y, ny in hist[1].items():
                mass[x - y] += nx * ny
        assert set(mass) == set(range(j + 1))
        assert all(2**j * mass[z] == math.comb(j, z) * mass.total() for z in mass)
        rows.append(
            dict(
                width=j,
                counts=[math.comb(j, z) for z in range(j + 1)],
                variance=f"1/{4 * j}",
            )
        )
    return rows


def measure(raw):
    plan = a.replay(raw)
    pool = {}
    rows = {}
    for k, i in [("split", 0), ("rival", 0), ("long", 1), ("held", 2)]:
        d = raw["samples"][i]
        p = plan[k]
        panel, laws = panels(d, p["source"], k == "rival")
        pool[k] = panel
        path, arms = recover(panel)
        lo, hi = laws
        links = [tuple(sorted(v)) for v in zip(path, path[1:])]
        observed = {(x, y): cells[1][-1] for _, x, y, cells in p["events"]}
        assert dict(zip(links, arms, strict=True)) == observed
        assert {i for i, x, y, *_ in p["final"] if x != y} == {path[0], path[-1]}
        j = [panel["owners"].index(v) for v in path]
        np.testing.assert_array_equal(
            2 * (lo[:, j].mean(axis=0) - hi[:, j].mean(axis=0)),
            [int(v == path[0]) + int(v == path[-1]) for v in path],
        )
        assert np.all(lo[:, j].sum(axis=1) == hi[0, j].sum() + 1)
        # Count local appointments at the actual contacts, never global elapsed time.
        local = Counter()
        stamps = []
        for _, x, y, *_ in d["ledger"]:
            local[x] += 1
            local[y] += 1
            if (x, y) in observed:
                stamps.append([x, local[x], y, local[y]])
        rows[k] = dict(
            path=path,
            strict_arms=arms,
            local_appointments=stamps,
            weighted=distribution(panel["owners"], laws, path),
            all_trial_totals=[int(lo[0, j].sum()), int(hi[0, j].sum())],
            double_minus_vacant_q2=[
                int(t) for t in 2 * (hi[:, j].mean(axis=0) - lo[:, j].mean(axis=0))
            ],
        )
    assert pool["split"] == pool["rival"]
    assert plan["split"]["final"] == plan["rival"]["final"]
    assert plan["split"]["events"][1:] == plan["rival"]["events"][1:]
    # The original 0974 opening had a nonzero current, its reversal has zero
    # for the same keyed terminal signs.
    shot = [plan[k]["events"][0][-1][1][2] for k in ["split", "rival"]]
    assert shot == [-3, 0]
    return pool, dict(
        release=raw["release"],
        manifest_sha256=raw["manifest_sha256"],
        inputs={k: a.c.digest(HERE / k) for k in ["archive.json", "openings.json"]},
        survey=len(raw["survey"]),
        both_left=[s for s, x, y in raw["survey"] if x * y],
        panels_match=True,
        opening_current_thirds=shot,
        records=rows,
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    pool, data = measure(json.loads((HERE / "archive.json").read_text()))
    for name, item in [("panels", pool), ("result", data)]:
        f = HERE / (name + ".json")
        if args.write:
            f.write_text(json.dumps(item, indent=2) + "\n")
        else:
            assert json.loads(f.read_text()) == item
