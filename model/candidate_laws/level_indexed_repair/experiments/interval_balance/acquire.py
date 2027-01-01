"""Acquire the two-pulse comparisons on settled level-indexed repair v0.1."""

from dataclasses import replace
import gzip
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path
import sys

import numpy as np


HERE = Path(__file__).resolve().parent
R = run_path(str(HERE / "balance.py"))
REGION = HERE.parent / "collective_current" / "two_remaining"


def opposite(priority):
    result = priority.copy()
    counts = (priority >= 0).sum(axis=1)
    for n in (2, 3):
        result[counts == n, :n] = priority[counts == n, :n][:, ::-1]
    return result


def install(a, paths):
    test, ref, pockets, out = paths
    start, stop = test[0], test[-1]
    assert np.all(a.stock[a.active] == 1)
    stock = a.stock.copy()
    stock[start] = 3
    hand = a.hand.copy()

    def door(u, v):
        assert a.active[u] and a.active[v]
        return a.near[u].tolist().index(v)

    # The source sends along both branches in one dispatch.
    s, t = door(start, test[1]), door(start, ref[1])
    hand[start] = s if (s+1) % 3 == t else t
    for route in (test[1:], ref[1:], [stop] + out):
        for u, v in zip(route, route[1:]):
            hand[u] = door(u, v)
    for u, x, y in pockets:
        assert door(u, x) == (int(hand[u])-1) % 3
        hand[x] = door(x, u)
        assert door(x, y) == (int(hand[x])-1) % 3
        hand[y] = door(y, x)

    busy = set(test + ref + out + [v for _, x, y in pockets for v in (x, y)])
    # Keep the three unused labels at fixed physical addresses.
    unused = [u for u in range(0, a.sink, 2) if a.active[u] and u not in busy]
    if a.level == 202:
        unused = [u for u in unused if 61700 <= a.names[u//2] <= 61800]
    sources = [test[1], ref[1], *unused[:3]]
    assert len(set(sources)) == 5 and all(v % 2 == 0 for v in sources)
    mask = np.zeros_like(a.mask)
    mask[sources] = [1, 2, 4, 8, 16]
    return replace(a, sources=sources, stock=stock, hand=hand, mask=mask)


def configure(a, pockets, word):
    hand = a.hand.copy()
    for (u, x, _), setting in zip(pockets, word, strict=True):
        assert setting in "ABC"
        hand[u] = (int(hand[u]) - int(setting != "A")) % 3
        hand[x] = (int(hand[x]) - int(setting == "C")) % 3
    return replace(a, hand=hand)


def delivered(run, test, ref, out):
    """The first three local entries at the join and the outside receipt."""
    v = test[-1]
    priority = run.a.priority[v].tolist()
    slots = [priority.index(h) + 3 for h in (test[-2], ref[-2])]
    first = next(event for event in run.journal(v) if event["kind"] == "debit")
    notice = next(event for event in run.journal(out[0]) if event["kind"] == "credit")
    assert notice["contact"] == first["contact"] and notice["packetLabels"] == first["packetLabels"]
    return [*slots, run.words(v)[:3].tobytes().hex(), notice["packetLabels"]]


def histories(run, paths, word, table):
    """Check that the inputs of each local timing comparison factor by setting."""
    test, ref, pockets, _ = paths
    mesh = run.a
    owner = {v: i for i, stage in enumerate(pockets) for v in stage}
    choices = {u: (x, y, code) for (u, x, y), code in zip(pockets, word, strict=True)}
    actual = []
    for u in test:
        actual.append(u)
        if u in choices:
            x, y, code = choices[u]
            if code != "A":
                actual.extend([x, u] if code == "B" else [x, y, x, u])
    # All pre-join traffic is one label per branch. No pair page or
    # installed reader credit travels ahead of the pulses.
    members = set(actual + ref)
    assert not members.intersection({0, mesh.bea})
    raw = {u: run.words(u).tobytes() for u in members}
    front = {u: 0 for u in members}
    parts = {k: [] for k in [None, *range(len(pockets))]}
    start, stop = test[0], test[-1]
    assert len(raw[start]) >= 2 and max(raw[start][:2]) < 3
    for route, label in ((actual, 1), (ref, 2)):
        for u, v in zip(route, route[1:]):
            # Identify the issue on this arm, including the sender's history
            # through it and the receiver's history before acceptance.
            side = mesh.near[u].tolist().index(v)
            pos = raw[start][:2].index(side) if u == start else front[u]
            assert raw[u][pos] == side + (0 if u == start else 8*label)
            out = int(mesh.hand[u]), raw[u][:pos+1]
            front[u] = pos + 1
            if v == stop:
                # The final comparison is the independent detector reading.
                # Stop the timing model at the last issue on each branch.
                into = None
            else:
                slot = mesh.priority[v].tolist().index(u)
                pos = front[v]
                assert raw[v][pos] == 3 + slot + (0 if u == start else 8*label)
                into = int(mesh.hand[v]), raw[v][:pos]
                front[v] += 1
            i, j = owner.get(u), owner.get(v)
            assert i is None or j is None or i == j
            parts[j if i is None else i].append((u, v, out, into))
    for k, entries in parts.items():
        key = (k, word[k] if k is not None else None)
        assert table.setdefault(key, entries) == entries


def interior(region, radius, dist):
    """Use physical register names in both nested Level 202 preparations."""
    template, index = region(86068, radius, dist)
    original = template.a
    del template
    original = replace(original, stock=original.active.astype(np.int32))

    def local(item):
        if isinstance(item, list):
            return [local(x) for x in item]
        return 2 * index[item // 2] + item % 2

    depth = np.array([dist.get(h, radius) for h in original.names]).repeat(2)
    return original, local, depth


def acquire(level, prepare, settlement):
    layout = R["PATHS"][str(level)]
    n = len(layout[2]) // 2
    rows = [[word, [], [], []] for word in R["programmes"](n)]
    if level == 202:
        dist = run_path(str(REGION / "joint_sphere.py"))["certificate"]()
        region = run_path(str(REGION / "gap_cones.py"))["prepare_region"]
    for reverse, radius in ((False, 144), (True, 150)):
        if level == 202:
            original, local, depth = interior(region, radius, dist)
            paths = local(layout)
        else:
            original = prepare(level, stock=1)
            paths = layout
        a = install(original, paths)
        if reverse:
            a = replace(a, priority=opposite(a.priority))
        test, ref, pockets, out = paths
        table = {}
        for word, readings, hashes, depths in rows:
            run = settlement(configure(a, pockets, word)).advance(reverse=reverse)
            assert run.settled
            if level == 202:
                # Any issue that could pay the artificial exterior invalidates
                # the complete-sphere argument, even after the reading.
                furthest = int(depth[run.debit[:-1] > 0].max())
                assert furthest < radius
                depths.append(furthest)
            histories(run, paths, word, table)
            readings.append(delivered(run, test, ref, out))
            hashes.append(run.fingerprint())
            del run
        assert len(table) == 1 + 3*len(pockets)
        print(level, reverse, len(rows), flush=True)
    return rows


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled.")
    sys.path.insert(0, str(HERE.parents[1]))
    from engine import Settlement, VERSION, prepare

    assert VERSION == "level_indexed_repair/0.1"
    trials = {key: acquire(int(key), prepare, Settlement) for key in R["PATHS"]}
    print(list(R["check"](trials)))
    raw = json.dumps(trials, separators=(",", ":"), sort_keys=True).encode()
    if "--record" in sys.argv:
        with R["FILE"].open("xb") as target:
            target.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(R["FILE"].read_bytes()) == raw
    print(sha256(raw).hexdigest())
