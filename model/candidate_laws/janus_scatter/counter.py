"""Identify three appointments from other homes, then predict a hidden counter."""

from collections import Counter
from hashlib import sha256
from itertools import combinations
import json
from multiprocessing import Pool
import sys

from . import alignment, order, panels, reader

FIRST, COUNT = 44240000, 256


def witnesses(near, group):
    selected = [group[0]]
    for _ in range(3):
        reached = set(selected)
        candidates = set(group) - reached
        while candidates:
            choice = min(candidates)
            reached.update(j for h in tuple(reached) for j in near[h])
            candidates = set(group) - reached
        selected.append(choice)
    return tuple(selected[1:])


def predictions(futures, indices, reports):
    """Reports do not include the owner in position 0."""
    if len(set(indices)) != 3 or min(indices) <= 0:
        raise ValueError("Expected three different homes outside the clock")
    matches, answers = set(), set()
    for future in futures:
        projected = [tuple(row[k] for k in indices) for row in future]
        for slots in combinations(range(len(future)), 3):
            if tuple(projected[i] for i in slots) != reports:
                continue
            matches.add(slots)
            increments = tuple(sum(1 + (future[i][0][0] < 0) for i in range(a+1, b+1))
                               for a, b in zip(slots, slots[1:]))
            answers.add(increments)
    return matches, answers


def score(data, actual, counts):
    near, books = data["near"], data["books"]
    edges = reader.wiring(near)
    groups = panels.groups(len(near))
    for k, group in enumerate(groups):
        peer = groups[1-k]
        markers = witnesses(near, peer)
        indices = tuple(peer.index(j) for j in markers)
        observations = alignment.fragment(books, edges, group, 6)
        trials = []
        for fixed in (actual, not actual):
            frames = panels.recover(near, observations, fixed)
            trials.append(alignment.forecast(frames, edges, peer, fixed, 12))

        reports, positions, clock = alignment.appointments(books, edges, peer)
        messages = tuple(tuple(report[j] for j in indices) for report in reports)
        correct = tuple(y-x for x, y in zip(clock, clock[1:]))
        for i, futures in enumerate(trials):
            c = counts[k][i]
            if not futures:
                if i == 0:
                    raise ValueError("True rule rejected by fragment")
                c["no_frame"] += 1
                continue
            matched, answers = predictions(futures, indices, messages)
            if i == 0 and (tuple(r-7 for r in positions) not in matched or correct not in answers):
                raise ValueError("True clock increment or appointment excluded")
            c[f"pairs_{len(answers)}"] += 1
            c[f"matches_{len(matched)}"] += 1
            if matched and correct not in answers:
                c["wrong_pair"] += 1
            if answers == {correct} and not alignment.consistent(positions, clock):
                c["unique_nonaffine"] += 1


def study(kernel, pool, rule):
    args = [(seed, None) for seed in range(FIRST, FIRST+COUNT)]
    counts = [[Counter(), Counter()] for _ in range(2)]
    digest = sha256()
    for line, data in order.verified(kernel, rule, args, pool):
        digest.update(line)
        score(data, rule == "fixed", counts)
    return dict(rule=rule, first=FIRST, count=COUNT, digest=digest.hexdigest(), groups=counts)


if __name__ == "__main__":
    with Pool(6) as pool:
        print(json.dumps([study(sys.argv[1], pool, r) for r in ("scatter", "fixed")], indent=2))
