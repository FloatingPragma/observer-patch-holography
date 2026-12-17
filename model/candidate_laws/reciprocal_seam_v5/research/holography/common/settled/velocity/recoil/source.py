"""A sharp strict source on the two enrolled lines with zero initial fields."""

import argparse
from collections import Counter
from itertools import pairwise
import json
from pathlib import Path

import numpy as np

from . import line, experiment as e

SEED = 202612171822
TRIALS = 2**36
OUTPUT = line.HERE / "source.json"
law = line.v.dynamics


def local():
    s = line.survey
    doc = json.loads((s.HERE / "sites.json").read_bytes())
    assert doc["manifest"] == line.register()["world"]["manifest"]
    edges, terminal = {}, {}
    for row in doc["rows"]:
        home = row[0]+doc["base"]
        terminal[home] = bytes.fromhex(row[3])[1]
        edges[home] = {other+doc["base"]: (rank, field)
                       for (other, rank), field in zip(s.lens.links(row).items(), row[5], strict=True)
                       if rank}
    return edges, terminal


def audit():
    edges, terminal = local()
    total = Counter()
    for i, outgoing in edges.items():
        for j, (t, field) in outgoing.items():
            if j in edges:
                assert edges[j][i] == (t, -field)
                if i < j:
                    total[abs(field)] += 1
    homes = line.register()["world"]["homes"]
    return dict(internal={str(k): v for k, v in sorted(total.items())},
                fields_along_links=[edges[i][j][1] for i, j in pairwise(homes)],
                final_loads=[terminal[h] for h in homes])


def spares(name):
    homes = line.register()[name]["homes"]
    if name == "world":
        edges, _ = local()
        candidates = [[(t, j) for j, (t, _) in edges[i].items() if j in edges and j not in homes]
                      for i in homes]
    else:
        g, ranks = line.v.sphere(4)
        candidates = [[(ranks[frozenset((i, j))], j) for j in g[i] if j not in homes]
                      for i in homes]
    leaves = [min(row) if row else None for row in candidates]
    used = [x[1] for x in leaves if x]
    assert len(set(used)) == len(used)
    return leaves


def pass_left(rank, j, prev, take):
    return take and prev and rank[j] < rank[j-1]


def best(rank, leaves):
    """Minimax over double hops to the left. The first edge stays clear."""
    for cap in range(1, len(rank)+1):
        pool = {(1, 0): (1, 0, (0,))}
        for j in range(1, len(rank)):
            after = {}
            for (height, prev), (cost, exits, path) in pool.items():
                for take in (0, 1):
                    end = height+1-2*take
                    extra = take and not pass_left(rank, j, prev, take)
                    if abs(end) > cap or (extra and (not leaves[j] or leaves[j][0] <= rank[j])):
                        continue
                    candidate = (cost+end**2, exits+int(extra), path+(take,))
                    key = (end, take)
                    if key not in after or candidate < after[key]:
                        after[key] = candidate
            pool = after
            if not pool:
                break
        if pool:
            return min(pool.values())[2]
    raise ValueError("No line schedule")


def plan(name, routed=True):
    registration = line.register()[name]
    homes = registration["homes"].copy()
    rank = registration["ranks"]
    n = len(homes)
    leaves = spares(name)
    route = best(rank, leaves) if routed else (0,)*(n-1)
    stock = [0]+[1]*(n-1)+[6]
    homes.append(leaves[0][1])
    appointments = [(leaves[0][0], 0, n, -3)]
    for j in range(n-1):
        take = route[j]
        appointments.append((rank[j], j, j+1, -4*take))
        if take and not pass_left(rank, j, route[j-1], take):
            appointments.append((leaves[j][0], j, len(homes), 4))
            stock.append(1)
            homes.append(leaves[j][1])
        if take and (j+1 == n-1 or not pass_left(rank, j+1, take, route[j+1])):
            stock[j+1] = 6
    # Compile the preselected path to sharp local questions. Relative
    # ranks suffice since tied contacts have disjoint endpoints.
    word = stock.copy()
    visits, choices, ranks = [], [], []
    for t, i, j, field in sorted(appointments):
        a, b = word[i], word[j]
        x, y = (5, 4) if field == -3 else (b, a) if field else (a, b)
        question = (field, law.LOADS[x], law.LOADS[y])
        terms = law.write(a, b, 0)
        kept = [v for v in terms if (v.flux, law.LOADS[v.left], law.LOADS[v.right]) == question]
        assert {(v.left, v.right) for v in kept} == {(x, y)}
        p = sum(abs(v.amplitude)**2 for v in kept)
        assert np.isclose(p, 0.5) or np.isclose(p, 1)
        if p < 0.75:
            choices.append(len(visits))
        for previous, other in zip(ranks, visits, strict=True):
            if previous == t:
                assert not {i, j}.intersection(other[:2])
        visits.append([i, j, *question])
        ranks.append(t)
        word[i], word[j] = x, y
    assert word == [5]+[1]*(n-1)+[4]+[6]*(len(homes)-n-1)
    entry = line.job(name, n)
    entry["initial"] = [-4*k for k in route]
    return dict(homes=homes, stock=stock, calls=ranks, visits=visits, fair=choices,
                terminal=word, release=entry)


def prepare(root=None):
    rows = {name+suffix: plan(name, not suffix) for name in ("world", "sphere")
            for suffix in ("", "_plain")}
    if root is not None:
        checked = line.run(root, {"plans": list(rows.values())})
        for row, other in zip(rows.values(), checked, strict=True):
            assert row["terminal"] == other["word"]
            assert [v[2] for v in row["visits"]] == other["fields"]
            target = [0.5 if k in row["fair"] else 1 for k in range(len(row["visits"]))]
            np.testing.assert_allclose(other["weights"], target, atol=1e-14, rtol=0)
    return rows


def probabilities(root=None):
    plans = prepare(root)
    jobs = [row["release"] for row in plans.values()]
    stream = line.collider(root, jobs) if root is not None else map(line.oph, jobs)
    for (name, row), steps in zip(plans.items(), stream, strict=True):
        if root is not None:
            np.testing.assert_allclose(steps, line.oph(row["release"]), atol=3e-14, rtol=0)
        u = np.eye(len(steps[0]))
        for step in steps:
            u = step @ u
        times = list(range(1, 6) if len(u) == 12 else range(5, 44))
        prob = e.placements(u, times[-1])[times]
        crosses = np.cumsum(prob[:, :0:-1], axis=1)[:, ::-1]
        yield name, row, times, prob, crosses


def experiment(root=None):
    rng = np.random.default_rng(SEED)
    shots = {}
    for name, row, times, p, f in probabilities(root):
        counts = rng.binomial(TRIALS, np.round(p, 10))
        fields = rng.binomial(TRIALS, np.round(f, 10))
        shots[name] = dict(plan=row, services=times, charge=counts.tolist(), field=fields.tolist())
    return dict(openings=line.register(), archive=audit(), seed=SEED, trials=TRIALS, shots=shots)


def read(row):
    fields = np.array(row["field"])/TRIALS
    charge = np.array(row["charge"])/TRIALS
    n = charge.shape[1]
    eps = 4/np.sqrt(TRIALS)+1e-10
    if np.any(abs(fields-np.cumsum(charge[:, :0:-1], axis=1)[:, ::-1]) > eps*np.arange(n, 1, -1)):
        raise ValueError("Field and charge positions disagree")
    return len(row["plan"]["fair"]), float(charge[-1] @ np.arange(n)), float(fields[-1].sum())


def render(doc):
    head = json.dumps({k: v for k, v in doc.items() if k != "shots"}, indent=1)
    rows = []
    for name, row in doc["shots"].items():
        block = []
        for k, v in row.items():
            if k in ("charge", "field"):
                value = "[\n"+",\n".join("    "+json.dumps(x) for x in v)+"\n   ]"
            else:
                value = json.dumps(v)
            block.append(f'   "{k}": '+value)
        rows.append(f'  "{name}": {{\n'+",\n".join(block)+"\n  }")
    return head[:-2]+',\n "shots": {\n'+",\n".join(rows)+"\n }\n}\n"


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("collider", type=Path)
    cli.add_argument("--write", action="store_true")
    args = cli.parse_args()
    doc = experiment(args.collider)
    print(doc["archive"])
    for key, sample in doc["shots"].items():
        print(key, read(sample), sample["plan"]["release"]["initial"])
    if args.write:
        OUTPUT.write_text(render(doc), encoding="utf-8", newline="\n")
    elif render(doc) != OUTPUT.read_text(encoding="utf-8"):
        raise ValueError("Check sharp primary replay")
