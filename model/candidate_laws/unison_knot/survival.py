"""Trace first active reads on sealed Relay records. No Knot signs are inferred."""

from collections import Counter
import json

import numpy as np

from ..unison_relay.latency.wake.read import PANELS
from ..unison_relay.local_reply.journal import distances
from ..unison_reply import front


def trace(arm, contacts=front._contacts):
    """Follow a vacancy or double until its first active read, then discard its tag."""
    info, tape, signs = arm
    if info["level"] != 0:
        raise ValueError("L0 only")
    loads = list(info["initial_loads"])
    tags = [None if x == 1 else a for a, x in enumerate(loads)]
    initial = set(tags) - {None}
    reads = {}
    pairs = []
    words = front._words(info)
    for k, (row, lab) in enumerate(zip(words, tape["lab"], strict=True), 1):
        changed = set()
        born = set()
        cursor = [0] * 20
        for a, b in contacts(lab):
            if lab[a, cursor[a]] != b or lab[b, cursor[b]] != a:
                raise ValueError("wrong appointment")
            w, r = int(row[a, cursor[a]]), int(row[b, cursor[b]])
            cursor[a] += 1
            cursor[b] += 1
            x, y, u, v = (w // p % 3 for p in (27, 9, 3, 1))
            if (
                w > 80
                or r != 27 * y + 9 * x + 3 * v + u
                or x + y != u + v
                or abs(u - v) > 1
                or (loads[a], loads[b]) != (x, y)
            ):
                raise ValueError("contact")
            if x != 1 and y != 1:
                p, q = tags[a], tags[b]
                if p is None or q is None or p == q or {p, q} & born:
                    raise ValueError("lost defect")
                if x == y:
                    pairs.append((k, x, (a, b), tuple(sorted((p, q)))))
                else:
                    born.update((p, q))
            if x != u:
                changed.update((a, b))
                tags[a], tags[b] = tags[b], tags[a]
            loads[a], loads[b] = u, v
        if cursor != [3] * 20:
            raise ValueError("incomplete write")
        asks = {a for a in changed if loads[a] == 1}
        if asks != set(np.flatnonzero(signs[k - 1])):
            raise ValueError("different read mask")
        seen = {tags[a] for a in asks if tags[a] is not None}
        if seen != born:
            raise ValueError("read before or after neutralization")
        for a in asks:
            tag = tags[a]
            if tag is not None:
                reads[tag] = (k, a)
                tags[a] = None
        for a, tag in enumerate(tags):
            if (tag is None) != (loads[a] == 1):
                raise ValueError("tag did not follow load")
    if (
        len(reads) != 2 * info["strict_repairs"]
        or set(reads) | (set(tags) - {None}) != initial
    ):
        raise ValueError("missing carrier")
    return sorted(pairs), reads


def classify(arm, events, reads):
    """Count encounters, including repeats of the same two incoming carriers."""
    tally = Counter()
    isolated = []
    degree = Counter(tag for *_, pair in events for tag in pair)
    for k, load, sites, (p, q) in events:
        tally["encounters"] += 1
        tally["vacancies" if load == 0 else "doubles"] += 1
        if p not in reads or q not in reads:
            tally["one_read" if p in reads or q in reads else "neither_read"] += 1
            continue
        (t, a), (u, b) = reads[p], reads[q]
        if min(t, u) < k:
            raise ValueError("read before encounter")
        tally["both_read"] += 1
        if min(t, u) == k:
            tally["same_write_at_least_one"] += 1
            continue
        tally["both_later"] += 1
        if a != b:
            tally["distinct_homes_later"] += 1
        if t != u:
            continue
        if a == b:
            raise ValueError("two signs at one home")
        tally["same_later_write"] += 1
        if degree[p] != 1 or degree[q] != 1:
            continue
        tally["isolated"] += 1
        isolated.append(
            dict(
                load=load,
                origins=[p, q],
                meeting=k,
                sites=list(sites),
                read=t,
                detectors=[a, b],
                hops=distances(arm[0]["neighbors"], a)[b],
                single_encounter=len(events) == 1,
            )
        )
    return tally, isolated


def report():
    counts = Counter()
    isolated = []
    keys = []
    for panel in PANELS:
        for key, arm in panel.load():
            keys.append(int(key))
            events, reads = trace(arm)
            tally, selected = classify(arm, events, reads)
            counts.update(tally)
            counts.update(
                starts=1,
                writes=len(arm[2]),
                no_writes=int(len(arm[2]) == 0),
                strict=len(reads) // 2,
                with_encounter=int(bool(events)),
                isolated_starts=int(bool(selected)),
            )
            isolated.extend(dict(key=key, **r) for r in selected)
    if keys != list(range(202612220, 202612604)):
        raise ValueError("incomplete or reordered Relay archive")
    return dict(counts=dict(counts), isolated=isolated)


if __name__ == "__main__":
    print(json.dumps(report(), indent=1))
