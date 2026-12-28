"""Test common radial orderings of the first changed working payees."""

import argparse
from collections import Counter, defaultdict, deque
from fractions import Fraction
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from survey import archive, distances, path, preparations  # noqa: E402


def cycle_or_ranks(edges):
    adjacency = defaultdict(set)
    for old, new in edges:
        adjacency[old].add(new)
    cycles = []
    for root in sorted(adjacency):
        parent = {root: None}
        todo = deque([root])
        while todo:
            here = todo.popleft()
            if root in adjacency.get(here, ()):
                back = []
                while here is not None:
                    back.append(here)
                    here = parent[here]
                circuit = list(reversed(back))
                i = circuit.index(min(circuit))
                cycles.append(circuit[i:] + circuit[:i])
                break
            for v in sorted(adjacency.get(here, ())):
                if v not in parent:
                    parent[v] = here
                    todo.append(v)
    if cycles:
        return min(cycles, key=lambda c: (len(c), c)), {}
    ranks = {}

    def rank(v):
        if v not in ranks:
            ranks[v] = max((rank(w) + 1 for w in adjacency.get(v, ())), default=0)
        return ranks[v]

    for u, v in edges:
        assert rank(u) > rank(v)
    return [], ranks


def analyze(seed):
    data = archive(seed)
    sites, after = preparations(data, "addition")
    sink = data["sink"]
    source_region = {h for pair in data["sourcePairs"] for h in pair}
    changed = {u for u in sites if after[u]["hand"] != sites[u]["hand"]}
    hands, graph = bytearray(sink), [()] * sink
    for h, row in sites.items():
        hands[h] = row["hand"]
        graph[h] = row["near"]
    depth = distances(graph, {0}, sink)
    weighted, unique, changes_at_threshold = Counter(), Counter(), Counter()
    at_site, reps = {}, {}
    for h in sorted(sites):
        for i, (u, k) in enumerate(path(graph, hands, h, sink)):
            if u in source_region:
                break
            if u not in changed:
                continue
            # No earlier change. Each previous visit contributes the same
            # cyclic increment in both flights, including any repeated visits.
            j = (k + after[u]["hand"] - sites[u]["hand"]) % 3
            old, new = graph[u][k], graph[u][j]
            if i and old != new and sink not in (old, new):
                order = (
                    "inward"
                    if depth[new] < depth[old]
                    else "outward"
                    if depth[old] < depth[new]
                    else "equal"
                )
                weighted[order] += 1
                for boundary in range(
                    min(depth[old], depth[new]) + 1, max(depth[old], depth[new]) + 1
                ):
                    changes_at_threshold[boundary] += (
                        1 if depth[new] > depth[old] else -1
                    )
                if u not in at_site:
                    unique[order] += 1
                assert at_site.setdefault(u, (old, new)) == (old, new)
                reps.setdefault((old, new), dict(launcher=h, payer=u, steps=i))
            break
    cycle, ranks = cycle_or_ranks(reps)
    witnesses = []
    if cycle:
        for u, v in zip(cycle, cycle[1:] + cycle[:1]):
            witnesses.append(dict(old=u, new=v, **reps[(u, v)]))
    # Keep one example for each observed hop sign even if a scalar fits.
    examples = {}
    for (old, new), info in reps.items():
        diff = depth[new] - depth[old]
        examples.setdefault(str(diff), dict(old=old, new=new, **info))
    return dict(
        launchCounts=dict(weighted),
        siteCounts=dict(unique),
        cycle=cycle,
        cycleWitnesses=witnesses,
        rank=ranks,
        hopExamples=examples,
        thresholdCountChanges=dict(changes_at_threshold),
        constraints=[
            {"old": old, "new": new, **rep} for (old, new), rep in sorted(reps.items())
        ],
    )


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--record", action="store_true")
    args = ap.parse_args()
    if not __debug__:
        ap.error("Verification needs assertions")
    assert cycle_or_ranks([(1, 2), (2, 3), (3, 1)])[0] == [1, 2, 3]
    assert cycle_or_ranks([(1, 2), (2, 3)])[1] == {3: 0, 2: 1, 1: 2}
    result = {str(s): analyze(s) for s in (1500, 1501)}
    pooled = {}
    for seed, r in result.items():
        for item in r["constraints"]:
            pooled.setdefault((item["old"], item["new"]), dict(opening=seed, **item))
    cycle, ranks = cycle_or_ranks(pooled)
    result["common"] = dict(
        cycle=cycle,
        rank=ranks,
        cycleWitnesses=[pooled[(u, v)] for u, v in zip(cycle, cycle[1:] + cycle[:1])],
    )
    # Changing the calibration f(d) weights threshold crossings at k by
    # f(k)-f(k-1). The most favourable weights are at the allowed extremes.
    for sign, seed in (("outward", "1500"), ("inward", "1501")):
        thresholds = result[seed]["thresholdCountChanges"]
        direction = 1 if sign == "outward" else -1
        plus = sum(max(0, direction * c) for c in thresholds.values())
        minus = -sum(min(0, direction * c) for c in thresholds.values())
        ratio = Fraction(minus, plus)
        assert ratio > 1
        shared_sums = {
            s: sum(
                c * (ratio if direction * thresholds.get(k, 0) > 0 else 1)
                for k, c in result[s]["thresholdCountChanges"].items()
            )
            for s in ("1500", "1501")
        }
        assert shared_sums[seed] == 0
        other = "1501" if seed == "1500" else "1500"
        assert direction * shared_sums[other] > 0
        result["common"][sign] = dict(
            limitingOpening=seed,
            infimum=str(ratio),
            sumsAtInfimum={s: str(v) for s, v in shared_sums.items()},
        )
    file = HERE / "directions.json"
    if args.record:
        file.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n")
    else:
        assert json.loads(json.dumps(result)) == json.loads(file.read_text())
    for s in ("1500", "1501"):
        print(
            s,
            result[s]["launchCounts"],
            result[s]["siteCounts"],
            result[s]["cycle"],
            flush=True,
        )
    print("Cycle across both openings:", cycle)
