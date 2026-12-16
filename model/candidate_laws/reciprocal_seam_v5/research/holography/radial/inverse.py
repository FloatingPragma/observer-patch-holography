"""Recover sharp v5 transfer histories from public loads and selected charge differences."""

from collections import Counter, defaultdict
from dataclasses import dataclass

import numpy as np


# A token consists of a known offset, an unknown charge name and its sign.
@dataclass(frozen=True)
class Token:
    bias: int
    name: int | None = None
    sign: int = 0


@dataclass
class Circuit:
    bias: np.ndarray  # signed current at each end, absent = -128
    word: dict  # unknown charge -> signed occurrences (owner, slot, sign)
    prior: dict  # free charge at opening, or signed allocation at strict birth
    transferred: int

    def endpoints(self):
        """The divergence of each column is a single oriented boundary edge."""
        edges = {}
        for name, visits in self.word.items():
            count = Counter()
            for i, _, sign in visits:
                count[i] += sign
            nonzero = sorted((v, i) for i, v in count.items() if v)
            if not nonzero:
                raise ValueError("closed current needs an extra comparison")
            assert [v for v, _ in nonzero] == [-1, 1]
            edges[name] = nonzero[0][1], nonzero[1][1]
        return edges

    def currents(self, charges):
        out = self.bias.copy()
        for name, visits in self.word.items():
            q = charges[name]
            if q not in self.prior[name]:
                raise ValueError("incompatible charge")
            for i, s, sign in visits:
                out[i, s] += sign * q
        return out


def trace(graph, back, start, finish, incoming, rank):
    """Use only existence, local order, public incoming loads and end loads."""
    n = len(graph)
    out = np.full_like(incoming, -1)
    events = []
    for i in range(n):
        slots = sorted(np.flatnonzero(rank[i]), key=lambda s: rank[i, s])
        assert len(set(rank[i, slots])) == len(slots)
        expected = int(start[i])
        for h, s in enumerate(slots):
            assert int(incoming[i, s]) == expected
            expected = int(
                incoming[i, slots[h + 1]] if h + 1 < len(slots) else finish[i]
            )
            out[i, s] = expected
            j, t = int(graph[i, s]), int(back[i, s])
            assert rank[i, s] == rank[j, t] and graph[j, t] == i and back[j, t] == s
            if i < j:
                events.append((rank[i, s], i, int(s), j, t))
        assert expected == finish[i]
    # Labels with the same charge are one unknown. No private bit.
    labels = [
        Token(0, i, 1) if v == 1 else Token(-3 if v == 2 else 0)
        for i, v in enumerate(start)
    ]
    bias = np.full_like(incoming, -128)
    word = defaultdict(list)
    prior = {i: (-3, 0, 1) for i, v in enumerate(start) if v == 1}
    exchanges = 0
    for _, i, s, j, t in sorted(events):
        pair = incoming[i, s], incoming[j, t]
        end = out[i, s], out[j, t]
        a, b = labels[i], labels[j]
        if abs(pair[0] - pair[1]) == 2:
            assert end == (1, 1)
            key = n + 3 * i + s
            prior[key] = (-3, 0)
            labels[i], labels[j] = Token(0, key, 1), Token(-3, key, -1)
        elif pair != end:
            assert end == pair[::-1] and abs(pair[0] - pair[1]) == 1
            labels[i], labels[j] = b, a
            exchanges += 1
        for home, slot, old in [(i, s, a), (j, t, b)]:
            new = labels[home]
            bias[home, slot] = new.bias - old.bias
            if new != old:
                for item, d in [(old, -1), (new, 1)]:
                    if item.name is not None:
                        word[item.name].append((home, slot, item.sign * d))
    # Each strict visit or exchange compares exactly one variable to a fixed charge.
    assert sum(map(len, word.values())) == 2 * (exchanges + sum(k >= n for k in prior))
    return Circuit(bias, dict(word), prior, exchanges)


def paths(edges):
    """Order every nonconstant component using only its public incidence."""
    adj = defaultdict(list)
    for key, (i, j) in edges.items():
        adj[i].append((j, key, -1))
        adj[j].append((i, key, 1))
    assert all(len(v) <= 2 for v in adj.values())
    used = set()
    for i in sorted(adj):
        if len(adj[i]) != 1 or adj[i][0][1] in used:
            continue
        nodes, links = [i], []
        while nxt := [t for t in adj[nodes[-1]] if t[1] not in used]:
            ((j, key, sign),) = nxt
            used.add(key)
            links.append((key, sign))
            nodes.append(j)
        yield nodes, links
    if used != set(edges):
        raise ValueError("charge differences alone have a cycle kernel")


def solve(circuit, query, exclude=None):
    """Read D only off a specified root of each path, chosen centrally by default."""
    offset = np.where(circuit.bias == -128, 0, circuit.bias).sum(axis=1)
    values = {}
    read = []
    lengths = []
    for nodes, links in paths(circuit.endpoints()):
        root = nodes.index(exclude) if exclude in nodes else len(links) // 2
        lengths.append(len(links))
        v = 0
        for i in range(root):
            read.append(nodes[i])
            v += int(query(nodes[i])) - int(offset[nodes[i]])
            key, sign = links[i]
            values[key] = v * sign
        v = 0
        for i in range(len(links) - 1, root - 1, -1):
            read.append(nodes[i + 1])
            v += int(query(nodes[i + 1])) - int(offset[nodes[i + 1]])
            key, sign = links[i]
            values[key] = -v * sign
    assert len(read) == len(set(read)) == len(values) == len(circuit.word)
    return circuit.currents(values), values, read, lengths
