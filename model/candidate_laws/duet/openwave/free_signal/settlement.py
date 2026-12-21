"""Every free continuation from the four specified signs settles almost surely."""

from collections import Counter, defaultdict
import json
from math import exp
from pathlib import Path
import sys

import numpy as np

from model.candidate_laws.duet import candidate as law
from model.candidate_laws.duet.openwave.second_meeting import successors
from model.candidate_laws.duet.quantum.instrument import Branch, event
from model.candidate_laws.duet.receipts import same

OUT = Path(__file__).with_suffix(".json")
PATH = (0, 1, 5, 19, 14, 10)
SPARE = 5


def ledger(sim):
    return (
        tuple(np.flatnonzero(sim.load == 0).tolist()),
        tuple(np.flatnonzero(sim.load == 2).tolist()),
        tuple(sim.electric.tolist()),
        int(sim.electric @ sim.electric),
    )


def starts(graph, s, t):
    """Check both cuts directly. No conditioning on these illustrative tags is needed."""
    load = np.ones(20, int)
    load[[0, 10, 15, 6]] += [s, -s, t, -t]
    sim = law.ExponentialRepair(load, *graph)
    sim.hands[:] = np.eye(5)[4]
    sim.reserve2[:] = law.MINIMUM2
    sim.reserve2[0] += 4
    sim.reserve2[[1, 5, 19, 14, 6, 15]] += 1
    sim.energy2 = sim.total()
    assert sim.energy2 == 120 + 2 * (SPARE + 4)
    sim.check()
    blank = ledger(sim)
    for a, b in zip(PATH, PATH[1:]):
        strict = b == 10
        bit = 0 if strict else int((a < b) == (s < 0))
        op = event(sim, tuple(sorted((a, b))), bit)
        key = (0, 0, 2, 2, 4, 4) if strict else (0, 0, 2, 4)
        row, answers = sim.compare(op, Branch(key))
        assert row["outcome"] == ("strict" if strict else "odd")
        assert all(r["probabilities"][i] > 0 for i, r in zip(key, answers, strict=True))
    assert set(np.flatnonzero(sim.load - 1)) == {6, 15}
    assert np.flatnonzero(sim.reserve2 - 6).tolist() == [6, 10, 14, 15]
    assert sim.reserve2.max() == 7 and int(sim.electric @ sim.electric) == 5
    return blank, ledger(sim)


def audit(adj, faces, start):
    """Close forward, then find the next strict comparison by actual predecessors."""
    seen = {start}
    pending = [start]
    parents = defaultdict(list)
    goals = set()
    stable = set()
    for x in pending:
        any_change = False
        for y in successors(adj, faces, x, SPARE):
            any_change = True
            if len(y[0]) < len(x[0]):
                goals.add(x)
            elif x[0]:
                parents[y].append(x)
            else:
                assert y[3] < x[3]
            if y not in seen:
                seen.add(y)
                pending.append(y)
        if not x[0] and not any_change:
            stable.add(x)

    steps = dict.fromkeys(goals, 1)
    todo = list(goals)
    for y in todo:
        for x in parents[y]:
            if x not in steps:
                steps[x] = steps[y] + 1
                todo.append(x)
    assert stable and all((x in steps) == bool(x[0]) for x in pending)
    summary = {}
    for count in range(1, 1 + len(start[0])):
        hist = Counter(n for x, n in steps.items() if len(x[0]) == count)
        summary[str(count)] = dict(
            ledgers=sum(hist.values()),
            min_steps_to_strict=[hist[k] for k in range(1, max(hist) + 1)],
        )
    return dict(
        pairs=summary,
        single_ledgers=len(seen) - len(steps),
    ), stable


def terminals(mesh, cycles, stable, s, t):
    rows = []
    for _, _, e, cost in sorted(stable, key=lambda x: (x[3], x[2])):
        field = s * np.array(e)
        d = cycles.T @ field
        assert np.max(abs(d)) <= 2
        assert all((z == 1) == (s == t) for z in (d[11] * d[5], d[9] * d[4]))
        rows.append(
            dict(
                s=s,
                t=t,
                cost=cost,
                spare_halves=2 * (SPARE + 4 - cost),
                edges=[
                    [a, b, int(z)] for (a, b), z in zip(mesh.pair.tolist(), field) if z
                ],
                contrasts=d.tolist(),
            )
        )
    return rows


def distinguish(rows, with_total):
    """Fixed t. Can the three incident readings at this home always distinguish s?"""
    result = []
    for i in range(20):
        signs = defaultdict(set)
        for r in rows:
            local = tuple((a, b, z) for a, b, z in r["edges"] if i in (a, b))
            key = r["t"], local, r["spare_halves"] if with_total else None
            signs[key].add(r["s"])
        if all(len(group) == 1 for group in signs.values()):
            result.append(i)
    return result


def exclusive(adj, faces, written):
    """Probe strict immediately after writer, then every allowed descent."""
    (strict,) = (y for y in successors(adj, faces, written, SPARE) if not y[0])
    assert strict[3] == 6
    costs = set()
    todo = [strict]
    for x in todo:
        children = list(successors(adj, faces, x, SPARE))
        if not children:
            costs.add(x[3])
        todo.extend(children)
    (cost,) = costs
    return cost


def collect():
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    graph = law.graph()
    mesh, _, cycles = graph
    adj = [{} for _ in range(20)]
    for edge, (i, j) in enumerate(mesh.pair.tolist()):
        adj[i][j], adj[j][i] = (edge, 1), (edge, -1)
    faces = [[(i, s) for i, s in enumerate(row) if s] for row in cycles.T.tolist()]
    result = {}
    records = []
    for t in (1, -1):
        blank, written = starts(graph, 1, t)
        for x, y in zip((blank, written), starts(graph, -1, -t), strict=True):
            assert y == (x[1], x[0], tuple(-z for z in x[2]), x[3])
        pre, stable = audit(adj, faces, blank)
        post, other = audit(adj, faces, written)
        assert stable == other
        cost = exclusive(adj, faces, written)
        assert cost == (2 if t == 1 else 5)
        result["same" if t == 1 else "opposite"] = dict(
            blank=pre,
            written=post,
            probe_strict_then_settle=cost,
        )
        for sign in (1, -1):
            records.extend(terminals(mesh, cycles, stable, sign, sign * t))
    result["terminals_for_both_starts"] = records
    result["fixed_t"] = dict(
        incident=distinguish(records, False),
        incident_plus_total=distinguish(records, True),
    )
    assert law.OFFER_WEIGHTS[0] == 0.65 and law.BETA == 1 / 16
    result["exclusive_probability_lower_bound"] = dict(
        blank=6 * (13 / 1200) ** 4 * (13 / 600) ** 2 * exp(-44 / 16),
        written=13 / 600 * exp(-7 / 16),
    )
    return result


def verify():
    result = collect()
    if not same(result, json.loads(OUT.read_text())):
        raise ValueError("Settlement check changed")
    return result


if __name__ == "__main__":
    if sys.argv[1:] == ["--write"]:
        OUT.write_text(json.dumps(collect(), indent=2) + "\n")
    else:
        print(json.dumps(verify(), indent=2))
