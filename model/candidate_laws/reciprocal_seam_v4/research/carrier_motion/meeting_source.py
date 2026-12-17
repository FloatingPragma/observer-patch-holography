"""Two independent leaf contacts and a connected control, from Level 202."""

import argparse
import json
from collections import Counter
from itertools import pairwise

import numpy as np

from . import destinations, slice
from .registration import HERE

FILE = HERE / "meeting_source.json"
# One five-holder path selected after looking for a simultaneous first
# visit of the two outer links. The others also act during free release.
PATH = [1597140020, 1597140008, 1597140011, 1597140009, 1597140014]
# A,B,C,D,E,F,G. All external contacts attach at G. The two extra
# leaves of the A-B-C-D-E path in this separate trial are F and G
# when restricting to the prepared seven holders.
FORK = [
    1549354427,
    1549354425,
    1549354378,
    1549354381,
    1549354383,
    1549354430,
    1549354373,
]
FORK_EDGES = ((1, 2), (2, 3), (3, 4), (3, 6), (1, 5), (0, 1))


def choose():
    source, d, r = destinations.read()
    names = d["names"]
    a = d["adjacent"]
    degree = (a >= 0).sum(axis=1)
    m, n = d["ab"].T
    inside = np.maximum(abs(m + n), abs(m - n)) < 2 * source["patch"]["radius"]
    i, j = np.nonzero(a >= 0)
    v = a[i, j]
    ok = (i < v) & inside[i] & inside[v] & ((degree[i] == 1) | (degree[v] == 1))
    candidates = list(zip(names[i[ok]].tolist(), names[v[ok]].tolist(), strict=True))
    frequency = Counter(k for contact in candidates for k in contact)
    arms = [(a, b) for a, b in candidates if frequency[a] == frequency[b] == 1]
    partner = {k: v for i, j in arms for k, v in ((i, j), (j, i))}
    teams = [[], []]
    for k, (_, pair, _) in enumerate(r["reports"]):
        if all(x in partner for x in pair):
            kinds = d["versions"][np.searchsorted(names, pair)] % 2
            assert kinds[0] == kinds[1]
            teams[kinds[0]].append([k, *pair])
    participants = {x for team in teams for _, i, j in team for x in (i, j)}
    links = [list(pair) for pair in arms if not participants.isdisjoint(pair)]
    return {
        "candidate_links": len(candidates),
        "disjoint_links": len(arms),
        "teams": teams,
        "links": links,
        "guide": PATH,
        "fork": FORK,
    }


def inspect(row):
    peers = {}
    for name, line in zip(row["names"], row["facts"], strict=True):
        clock, start, settled, vote, ports = line
        assert 0 <= clock <= 3000 and 0 <= start <= 2 and 0 <= settled <= 2
        assert sorted(p[0] for p in ports) == (
            [1, 3, 10] if clock % 2 == 0 else [0, 2, 8]
        )
        peers[name] = {}
        for j, (p, k, back, q, other, rank, reverse) in enumerate(ports):
            assert slice.PEER[p] == q
            if (vote >> j) & (other >> back) & 1:
                assert rank == reverse > 0
                peers[name][k] = (p, q, rank)
    for a, b in row["links"]:
        assert b in peers[a] and a in peers[b]
        p, q, num = peers[a][b]
        assert peers[b][a] == (q, p, num)
        assert min(len(peers[a]), len(peers[b])) == 1
    for i, name in enumerate(PATH[:-1]):
        assert set(peers[name]) == set(PATH[max(i - 1, 0) : i] + [PATH[i + 1]])
    assert PATH[-2] in peers[PATH[-1]]
    ranks = []
    for a, b in pairwise(PATH):
        p, q, num = peers[a][b]
        assert peers[b][a] == (q, p, num) and p < 4
        ranks.append(num)
    assert ranks == [4, 30, 15, 8]
    facts = dict(zip(row["names"], row["facts"], strict=True))
    assert [facts[k][:3] for k in PATH] == [[260 - i, 1, 1] for i in range(5)]
    assert [facts[k][:3] for k in FORK] == [
        [2098, 1, 1],
        [2097, 1, 1],
        [2096, 0, 1],
        [2095, 2, 1],
        [2096, 1, 1],
        [2098, 1, 1],
        [2094, 1, 1],
    ]
    for i, name in enumerate(FORK):
        want = {FORK[b] for a, b in FORK_EDGES if a == i} | {
            FORK[a] for a, b in FORK_EDGES if b == i
        }
        assert set(peers[name]).intersection(FORK) == want
        if i != 6:
            assert set(peers[name]) == want
    for (i, j), priority in zip(FORK_EDGES, [4, 5, 6, 10, 15, 26], strict=True):
        p, q, order = peers[FORK[i]][FORK[j]]
        assert order == priority and peers[FORK[j]][FORK[i]] == (q, p, priority)
    return peers


def read():
    raw = json.loads(FILE.read_bytes())
    for k, v in choose().items():
        assert raw[k] == v
    meta, d, _ = destinations.read()
    for k in ("run", "release", "seed", "manifest_sha256", "files_sha256"):
        assert meta[k] == raw[k]
    peers = inspect(raw)
    for k, line in zip(raw["names"], raw["facts"], strict=True):
        if k not in PATH and k not in FORK:
            idx = np.searchsorted(d["names"], k)
            assert d["names"][idx] == k and d["versions"][idx] == line[0]
            assert set(peers[k]) == {
                int(d["names"][u]) for u in d["adjacent"][idx] if u >= 0
            }
    return raw


def extract():
    selection = choose()
    src, keys, nodes, _, versions, _, adj, back, ports, votes, rows = slice.read_inputs(
        slice.BASE
    )
    names = sorted(
        set(PATH) | set(FORK) | {k for edge in selection["links"] for k in edge}
    )
    ix = np.searchsorted(keys, names)
    slots = np.searchsorted(nodes, ix)
    assert np.array_equal(keys[ix], names) and np.array_equal(nodes[slots], ix)
    facts = []
    for idx, s in zip(ix, slots, strict=True):
        assert rows[idx, 47] == 1
        line = []
        for j in range(3):
            other = adj[idx, j]
            rev = int(back[idx, j])
            assert adj[other, rev] == idx and back[other, rev] == j

            def priority(v, k):
                return int(rows[v, 8 + 2 * k]) + 256 * int(rows[v, 9 + 2 * k])

            line.append(
                list(
                    map(
                        int,
                        (
                            ports[idx, j],
                            keys[other],
                            rev,
                            ports[other, rev],
                            votes[other],
                            priority(idx, j),
                            priority(other, rev),
                        ),
                    )
                )
            )
        facts.append(
            [
                int(versions[s]),
                int(rows[idx, 0]),
                int(rows[idx, 1]),
                int(votes[idx]),
                line,
            ]
        )
    result = {
        k: src[k] for k in ("run", "release", "seed", "manifest_sha256", "files_sha256")
    }
    result.update(selection, names=names, facts=facts)
    inspect(result)
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--verify", action="store_true")
    if parser.parse_args().verify:
        assert extract() == read()
    else:
        print(json.dumps(extract(), separators=(",", ":")))
