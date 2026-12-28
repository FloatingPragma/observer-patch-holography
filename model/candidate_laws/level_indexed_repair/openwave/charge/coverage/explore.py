"""Close the two-generator native preparation and response sets on one measured opening."""

from collections import Counter, defaultdict, deque
from itertools import product
from pathlib import Path
import json
import runpy

HERE = Path(__file__).resolve().parent
SOURCE = HERE.parent / "junctions/return_probe/held"
MODEL = runpy.run_path(str(SOURCE / "predict.py"))
HUBS = (0, 1)


def survey(seed=5007, reverse=False):
    cal = MODEL["read"]("calibration.json.gz")
    row = next(
        r for r in cal["openings"] if r["seed"] == seed and r["reverse"] == reverse
    )
    near, priority = cal["near"], cal["priority"][int(reverse)]
    hand = bytes(MODEL["measured_hands"](row["books"], near, priority))
    return hand, near, priority


def advance(hand, near, inlet, hub):
    copy = list(hand)
    word = MODEL["walk"](near, inlet, copy, hub, hub)
    return bytes(copy), bytes.fromhex(word)


def graph():
    start, near, priority = survey()
    inlets = [{u: 3 + k for k, u in enumerate(priority[h]) if u >= 0} for h in HUBS]
    states, index, parent, depth = [start], {start: 0}, [None], [0]
    transitions, outputs = [], []
    for old, hand in enumerate(states):
        destinations, responses = [], []
        for hub in HUBS:
            succ, out = advance(hand, near, inlets[hub], hub)
            if succ not in index:
                index[succ] = len(states)
                states.append(succ)
                parent.append((old, hub))
                depth.append(depth[old] + 1)
            destinations.append(index[succ])
            responses.append(out)
        transitions.append(tuple(destinations))
        outputs.append(tuple(responses))
    return transitions, outputs, parent, depth


def partition(transitions, labels):
    colours = [0] * len(labels)
    counts, last_split = [], None
    while True:
        first = None
        ids, new, witnesses = {}, [], {}
        for i, (ports, nxt) in enumerate(zip(labels, transitions, strict=True)):
            key = (ports, colours[nxt[0]], colours[nxt[1]])
            cl = ids.setdefault(key, len(ids))
            new.append(cl)
            if colours[i] not in witnesses:
                witnesses[colours[i]] = (i, cl)
            elif witnesses[colours[i]][1] != cl:
                a = witnesses[colours[i]][0]
                pair = (a, i)
                if first is None or pair < first:
                    first = pair
        counts.append(len(ids))
        if new == colours:
            return new, counts[:-1], last_split
        colours = new
        last_split = first


def history(parent, node):
    out = []
    while parent[node] is not None:
        node, hub = parent[node]
        out.append(hub)
    return out[::-1]


def distinguishing(a, b, transitions, outcomes):
    queue = deque([(a, b, ())])
    seen = set()
    while queue:
        i, j, pre = queue.popleft()
        if (i, j) in seen:
            continue
        seen.add((i, j))
        for h in HUBS:
            w = (*pre, h)
            if outcomes[i][h] != outcomes[j][h]:
                return w
            queue.append((transitions[i][h], transitions[j][h], w))
    return ()


def calculate():
    transitions, outcomes, parents, depths = graph()
    full_classes, counts, latest = partition(transitions, outcomes)
    assert latest is not None
    a, b = latest
    probe = distinguishing(a, b, transitions, outcomes)
    mono, current = set(), 0
    while current not in mono:
        mono.add(current)
        current = transitions[current][0]
    assert current == 0
    compressed = [
        tuple(tuple(w.count(x) for x in range(6)) for w in ports) for ports in outcomes
    ]
    count_classes, reduced, _ = partition(transitions, compressed)

    def travel(state, program):
        for action in program:
            state = transitions[state][action]
        return state

    assert all(
        len({edges[h] for edges in transitions}) == len(transitions) for h in HUBS
    )
    assert all(
        transitions[transitions[i][0]][1] == transitions[transitions[i][1]][0]
        for i in range(len(transitions))
    )
    assert all(
        travel(i, [0] * 162) == i and travel(i, [1] * 162) == i
        for i in range(len(transitions))
    )
    assert all(travel(i, [0, 1] * 6) == i for i in range(len(transitions)))

    def classes_after_multiplication(n):
        return Counter(
            travel(0, history(parents, i) * n) for i in range(len(transitions))
        )

    multiples = {}
    for n in (2, 3):
        roots = classes_after_multiplication(n)
        multiples[n] = {
            "image": len(roots),
            "lifts": sorted(set(roots.values())),
            "singleRoots": [roots[transitions[0][h]] for h in HUBS],
        }
    individual = [[h] * 6 for h in HUBS]
    common = [0, 1] * 6
    assert travel(0, common) == 0
    challenges = {
        "lateA": [history(parents, a), list(probe)],
        "lateB": [history(parents, b), list(probe)],
    }
    for h, sequence in enumerate(individual):
        test = list(distinguishing(0, travel(0, sequence), transitions, outcomes))
        assert test
        challenges[f"blank{h}"] = [[], test]
        challenges[f"separate{h}"] = [sequence, test]
        challenges[f"joint{h}"] = [common, test]
    # Equal responses need not be identified in full to measure parity.
    parity = [d % 2 for d in depths]
    assert all(
        parity[j] != parity[i] for i, pair in enumerate(transitions) for j in pair
    )

    def transcript(state, program):
        output = []
        for hub in program:
            output.append(outcomes[state][hub])
            state = transitions[state][hub]
        return tuple(output)

    def cells(menu):
        buckets = defaultdict(list)
        for i in range(len(transitions)):
            buckets[tuple(transcript(i, program) for program in menu)].append(i)
        return buckets.values()

    all_two = cells(list(product(HUBS, repeat=2)))
    uncertain = [group for group in all_two if len({parity[i] for i in group}) > 1]
    menu = [(0, 0, 0), (1, 0, 1)]
    assert all(len({parity[i] for i in group}) == 1 for group in cells(menu))
    opposite = min(
        (i, j)
        for group in uncertain
        for i in group
        for j in group
        if i < j and parity[i] != parity[j]
    )
    i, j = opposite
    decisive = next(w for w in menu if transcript(i, w) != transcript(j, w))
    challenges["parityA"] = [history(parents, i), list(decisive)]
    challenges["parityB"] = [history(parents, j), list(decisive)]
    longest = depths.index(max(depths))
    challenges["cycle0"] = [[0] * 162, [0]]
    challenges["cycle1"] = [[1] * 162, [0]]
    challenges["twoStandards1"] = [[1] * 324, [0]]
    challenges["mixedCycle"] = [[0, 1, 1] * 162, [0]]
    challenges["lastPreparation"] = [history(parents, longest), [1]]
    return {
        "parityAmbiguousAtDepthTwo": sum(map(len, uncertain)),
        "parityPrograms": menu,
        "multiples": multiples,
        "challenges": challenges,
        "count": len(transitions),
        "maxDepth": max(depths),
        "zeroOnly": len(mono),
        "visible": len(set(full_classes)),
        "completionDepth": len(counts),
        "counts": counts,
        "countClasses": len(set(count_classes)),
        "countDepth": len(reduced),
        "depthHistogram": dict(sorted(Counter(depths).items())),
        "latestPair": [history(parents, a), history(parents, b)],
        "probe": list(probe),
    }


if __name__ == "__main__":
    import sys

    text = json.dumps(calculate(), indent=2, sort_keys=True) + "\n"
    dest = HERE / "readings.json"
    if sys.argv[1:] == ["--record"]:
        dest.write_text(text)
    assert dest.read_text() == text
    print(
        "972 preparations; 5 challenges distinguish every pair; neither source has a double or triple root."
    )
