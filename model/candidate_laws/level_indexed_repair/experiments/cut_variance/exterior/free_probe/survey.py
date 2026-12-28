"""Compare every single-unit flight on two settled source preparations."""

import argparse
from collections import Counter, deque
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
CUT = HERE.parents[1]
sys.path.insert(0, str(CUT / "entropy_volume/material_probe"))
from read_probe import after_source, book, load  # noqa: E402

CASES = {"relocation": ("location", 10, 11), "addition": ("present", 0, 1)}


def archive(seed):
    base = CUT if seed == 1500 else CUT / "nested_sources"
    return load(base / f"books-202-{seed}.json.gz")


def preparations(data, case):
    sites = {int(h): row for h, row in data["sites"].items()}
    mode, *masks = CASES[case]
    return [
        after_source(sites, book(data["modes"][mode]["runs"][str(m)]["words"]))
        for m in masks
    ]


def distances(graph, sources, sink):
    depth = {h: 0 for h in sources}
    queue = deque(depth)
    while queue:
        u = queue.popleft()
        for v in graph[u]:
            if v != sink and v not in depth:
                depth[v] = depth[u] + 1
                queue.append(v)
    return depth


def path(graph, hands, start, sink):
    # Independent launches share only the opening. Replay one ordinary payer
    # and advance its door once per actual issue, including repeat visits.
    hand = bytearray(hands)
    u = start
    while u != sink:
        k = hand[u]
        yield u, k
        hand[u] = (k + 1) % 3
        u = graph[u][k]


def flight_pair(graph, hands, start, sink, sources):
    left, right = (path(graph, h, start, sink) for h in hands)
    contact = False
    for step, (u, k) in enumerate(left):
        v, j = next(right)
        assert u == v
        contact |= u in sources
        if k != j:
            assert hands[0][u] != hands[1][u]
            left_end, right_end = (u, k), (u, j)
            for left_end in left:
                pass
            for right_end in right:
                pass
            return dict(
                payer=u,
                step=step,
                sides=[k, j],
                beforeContact=not contact,
                exits=[left_end, right_end],
            ), left_end
    assert next(right, None) is None
    return None, (u, k)


def survey(data, case):
    sink = data["sink"]
    graph = [()] * sink
    hands = [bytearray(sink), bytearray(sink)]
    states = preparations(data, case)
    for h in states[0]:
        graph[h] = states[0][h]["near"]
        for i in range(2):
            hands[i][h] = states[i][h]["hand"]
    sources = {h for pair in data["sourcePairs"] for h in pair}
    depth = distances(graph, sources, sink)
    assert set(depth) == set(states[0])
    changed = sorted(h for h in depth if hands[0][h] != hands[1][h])
    single_source = list(path(graph, hands[0], 0, sink)) if case == "addition" else []
    source_visits = Counter(h for h, _ in single_source)
    if single_source:
        assert set(changed) == {h for h, n in source_visits.items() if n % 3}
    counts = Counter()
    histogram = Counter()
    selected = {}
    best = {}
    for h in sorted(depth):
        outcome, terminal = flight_pair(graph, hands, h, sink, sources)
        counts["launches"] += 1
        if single_source:
            counts["sameIsolatedExitAsSource"] += int(terminal == single_source[-1])
        if outcome is None:
            role, score = "identical", (depth[h], -h)
        else:
            u = outcome["payer"]
            payees = [graph[u][k] for k in outcome["sides"]]
            assert u in changed and ((h in changed) == (outcome["step"] == 0))
            counts["differingFlights"] += 1
            counts["differingLaunchIssues"] += int(h == u and outcome["step"] == 0)
            counts["differingExitDoors"] += int(
                outcome["exits"][0] != outcome["exits"][1]
            )
            if single_source and outcome["exits"][0] != outcome["exits"][1]:
                assert terminal == single_source[-1]
            if outcome["beforeContact"]:
                counts["beforeContact"] += 1
                histogram[depth[u]] += 1
                if sink in payees or len(set(payees)) != 2:
                    continue
                counts["beforeContactTwoWorkingPayees"] += 1
                role, score = "beforeContact", (depth[u], depth[h], -h)
            else:
                role, score = "afterContact", (depth[h], -h)
        if h not in sources and (role not in best or score > best[role]):
            best[role] = score
            selected[role] = h
    counts["identicalFlights"] = counts["launches"] - counts["differingFlights"]
    assert counts["differingLaunchIssues"] == len(changed)
    assert sum(histogram.values()) == counts["beforeContact"]
    selected.update(observer45=45, observer66=66)
    details = {}
    for h in sorted(set(selected.values())):
        value, terminal = flight_pair(graph, hands, h, sink, sources)
        details[str(h)] = {
            "launcherDepth": depth[h],
            "initialExit": terminal,
            "fork": value,
        }
        if value:
            u = value["payer"]
            value["payees"] = [graph[u][k] for k in value["sides"]]
            value["payerDepth"] = depth[u]
    keys = (
        "launches",
        "identicalFlights",
        "differingFlights",
        "differingLaunchIssues",
        "differingExitDoors",
        "beforeContact",
        "beforeContactTwoWorkingPayees",
    )
    if single_source:
        keys += ("sameIsolatedExitAsSource",)
    return dict(
        counts={k: counts[k] for k in keys},
        changedHands=changed,
        isolatedSourceExit=single_source[-1] if single_source else None,
        beforeContactByDepth=dict(histogram),
        selected=selected,
        forecasts=details,
    )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true")
    opt = parser.parse_args()
    if not __debug__:
        parser.error("Verification needs assertions")
    out = {}
    for seed in (1500, 1501):
        data = archive(seed)
        out[str(seed)] = {}
        for case in CASES:
            result = survey(data, case)
            out[str(seed)][case] = result
            print(seed, case, result["counts"], result["selected"], flush=True)
    receipt = HERE / "forecasts.json"
    if opt.record:
        receipt.write_text(json.dumps(out, indent=2, sort_keys=True) + "\n")
    else:
        assert json.loads(json.dumps(out)) == json.loads(receipt.read_text())


if __name__ == "__main__":
    main()
