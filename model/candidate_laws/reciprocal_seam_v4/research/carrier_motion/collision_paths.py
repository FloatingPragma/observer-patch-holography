"""A second registered free arm and the booked connections to both receivers.

The archive supplies only the contacts. The two coherent preparations,
wire selections, matched writes, held spectators and releases are new.
"""

import argparse
import json
from itertools import pairwise

import numpy as np

from . import reply_chart, reply_pulse, slice
from .registration import HERE, digest

FILE = HERE / "collision_paths.json"
LEFT = tuple(reply_pulse.NAMES)


def inspect(data):
    assert data["manifest_sha256"] == slice.MANIFEST
    assert data["chart_sha256"] == digest(reply_chart.META)
    meta = json.loads(reply_chart.META.read_bytes())
    for k in ("seed", "release", "run", "files_sha256", "receiver_offset"):
        assert data[k] == meta[k]
    names = data["line"]
    assert len(names) == len(set(names)) >= 16
    assert names[6::-1] == list(LEFT)
    assert len(data["seams"]) + 1 == len(names) == len(data["versions"])
    assert max(data["versions"]) < slice.LIMIT
    assert all(abs(a - b) == 1 for a, b in pairwise(data["versions"]))
    ranks = []
    prior = None
    for a, b, p, q, s, t, k, r in data["seams"]:
        assert a in range(3) and b in range(3) and prior != a
        assert slice.PEER[p] == q
        assert (s >> a) & (t >> b) & 1 and k == r > 0
        prior = b
        ranks.append(k)
    arms = [(names[6::-1], ranks[5::-1]), (names[-7:], ranks[-6:])]
    assert data["degrees"][:6] == [1, 2, 2, 2, 2, 2]
    assert data["degrees"][-6:] == [2, 2, 2, 2, 2, 1]
    for _, row in arms:
        a, b, c, d, e, f = row
        assert a < b > c > d > e < f and len(set(row)) == 6
    # On L use A..D, outer two exchanges before the middle one.
    # On R use D..G, the middle exchange first.
    l, r = arms
    data.update(
        arms=arms,
        receivers=[(l[0][:4], l[1][:3], 3), (r[0][3:], r[1][3:], 4)],
    )
    return data


def read():
    return inspect(json.loads(FILE.read_bytes()))


def exchanges(path, destinations, taps, spare=None):
    """Route both selected wires and two known background wires.

    Insert the desired labels by adjacent transpositions, from the left.
    This permutation depends on the apparatus only, never an outcome.
    """
    order = list(path)
    dark = path[7:9] if spare is None else spare
    targets = [taps[0], *dark, taps[1]]
    assert len(set(targets)) == 4
    start = min(path.index(owner) for owner in destinations)
    if path[start] == destinations[-1]:
        destinations = destinations[::-1]
        targets.reverse()
    assert path[start : start + 4] == destinations
    # Fill the prefix with the remaining wires, preserving their order.
    rest = [key for key in order if key not in targets]
    wanted = rest[:start] + targets + rest[start:]
    for i, name in enumerate(wanted):
        j = order.index(name, i)
        while j > i:
            yield path[j - 1], path[j]
            order[j - 1], order[j] = order[j], order[j - 1]
            j -= 1
    assert order == wanted


def routing(data, destinations, filtered=False):
    """Check every possible tap pair, even a pair with a missed launch."""
    path = data["line"]
    (left, _), (right, _) = data["arms"]
    choices = []
    for a in left[3:6]:
        for b in right[3:6]:
            labels = dict(zip(path, path, strict=True))
            count = 0
            for i, j in exchanges(path, destinations, (a, b)):
                labels[i], labels[j] = labels[j], labels[i]
                count += 1
            assert [labels[k] for k in destinations] == [a, path[7], path[8], b]
            if filtered:
                # Two inner outputs are now the inputs of interest.
                # Replace both unused outputs by untouched backgrounds.
                spare = [next(i for i in path if labels[i] == x) for x in path[9:11]]
                tags = [labels[i] for i in destinations[1:3]]
                for i, j in exchanges(path, destinations, destinations[1:3], spare):
                    labels[i], labels[j] = labels[j], labels[i]
                    count += 1
                assert [labels[k] for k in destinations] == [
                    tags[0],
                    *path[9:11],
                    tags[1],
                ]
            choices.append(count)
    return choices


def extract():
    src, keys, nodes, _, versions, _, adj, back, ports, vote, rows = slice.read_inputs(
        slice.BASE
    )
    # Access the large arrays sequentially before following sparse links.
    keys, adj, back = map(np.copy, (keys, adj, back))
    priority = np.ascontiguousarray(rows[:, 8:14]).view("<u2")
    version = np.full(len(keys), -1, dtype=np.int32)
    version[nodes] = versions

    def contacts(where):
        return (
            (vote[where, None] >> np.arange(3)) & (vote[adj[where]] >> back[where]) & 1
        ).astype(bool)

    def inward(i):
        path = [i]
        while version[i] > 0:
            near = adj[i, contacts(np.array([i]))[0]]
            i = min(j for j in near if version[j] == version[i] - 1)
            path.append(i)
        return path

    # Search only the registered release for the required priority
    # inequalities. No mark, detector or collision result selects a path.
    inner = nodes[versions < slice.LIMIT]
    seq = inner[contacts(inner).sum(axis=1) == 1, None]
    pr = np.zeros((len(seq), 0), dtype=np.int64)
    for k in range(6):
        u = seq[:, -1]
        active = contacts(u)
        if k:
            active &= adj[u] != seq[:, -2, None]
        ii, jj = np.nonzero(active & (active.sum(axis=1) == 1)[:, None])
        p = priority[u[ii], jj]
        ok = (p > 0) & (version[adj[u[ii], jj]] < slice.LIMIT)
        if k:
            ok &= (p < pr[ii, -1]) if k in (1, 5) else (p > pr[ii, -1])
        seq = np.c_[seq[ii], adj[u[ii], jj]][ok]
        pr = np.c_[pr[ii], p][ok]
    left = np.searchsorted(keys, LEFT).tolist()
    lhs = inward(left[0])
    candidates = []
    for right, rank in zip(seq[:, ::-1], pr, strict=True):
        if len(set(rank)) < 6 or not set(left).isdisjoint(right):
            continue
        rhs = inward(right[0])
        mid = next(x for x in rhs if x in lhs)
        wire = lhs[: lhs.index(mid)] + [mid] + rhs[: rhs.index(mid)][::-1]
        line = left[::-1] + wire[1:-1] + right.tolist()
        if len(line) >= 16 and len(set(line)) == len(line):
            candidates.append(line)
    route = min(candidates, key=lambda x: (len(x), x))
    facts = []
    for i, j in pairwise(route):
        a = np.flatnonzero(adj[i] == j).item()
        b = back[i, a]
        assert adj[j, b] == i and back[j, b] == a
        facts.append(
            list(
                map(
                    int,
                    [
                        a,
                        b,
                        ports[i, a],
                        ports[j, b],
                        vote[i],
                        vote[j],
                        priority[i, a],
                        priority[j, b],
                    ],
                )
            )
        )
    out = {
        **src,
        "chart_sha256": digest(reply_chart.META),
        "line": keys[route].tolist(),
        "versions": version[route].tolist(),
        "degrees": contacts(np.array(route)).sum(axis=1).tolist(),
        "seams": facts,
    }
    inspect(out.copy())
    return out


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--verify", action="store_true")
    if parser.parse_args().verify:
        assert extract() == json.loads(FILE.read_bytes())
    else:
        print(json.dumps(extract(), separators=(",", ":")))
