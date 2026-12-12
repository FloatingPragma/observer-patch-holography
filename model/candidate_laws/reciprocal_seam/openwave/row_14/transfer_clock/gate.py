"""Native exchanges on a balanced tree, read early against late."""

from dataclasses import dataclass
from fractions import Fraction as F
from itertools import pairwise

import networkx as nx

from ....electric import CHARGE_THIRDS as Q, swap_term


def check(ok, name):
    if not ok:
        raise ValueError(name)


def path_word(path):
    seq = list(pairwise(path))
    return seq + seq[:-1][::-1]


def fields(tree, labels):
    """Orient each edge from smaller to larger row and balance every cut."""
    check(
        nx.is_tree(tree)
        and set(tree) == set(labels)
        and sum(Q[v] for v in labels.values()) == 0,
        "tree inventory",
    )
    out = {}
    for a, b in sorted(tuple(sorted(e)) for e in tree.edges):
        s = tree.copy()
        s.remove_edge(a, b)
        out[a, b] = sum(Q[labels[v]] for v in nx.node_connected_component(s, a))
    return out


def apply(labels, initial, word):
    """Check all intermediate labels, outward signs and undo on the parked field."""
    moves = dict(labels)
    x = dict(initial)

    def book(a, b):
        edge = tuple(sorted((a, b)))
        term = swap_term(moves[a], moves[b])
        check(term.amplitude == 1 and term.collar is None, "clean swap")
        moves[a], moves[b] = term.left, term.right
        x[edge] += int(term.flux) * (1 if a < b else -1)

    for a, b in word:
        book(a, b)
    output = dict(moves)
    d = {e: x[e] - initial[e] for e in x if x[e] != initial[e]}
    for a, b in reversed(word):
        book(a, b)
    check(moves == labels and x == initial, "inverse")
    return output, d


@dataclass(frozen=True)
class Readout:
    # D(0)+iD(pi/2) uses the detector convention in README.md.
    phase: F
    square: int
    visibility_ppm_lower: int


def compare(initial, d, tilt=None):
    """An angle and a certified visibility floor. All quantities refer to one record."""
    square = sum(x * x for x in d.values())
    step = square + 2 * sum(initial[e] * x for e, x in d.items())
    beta = sum((tilt or {}).get(e, 0) * x for e, x in d.items())
    angle = -F(step, 108) - beta
    check(abs(angle) < 3, "unwrap")
    # sqrt(12)/648 < 0.005346 from the universal face bound.
    loss = F(5346 * square, 10**6)
    check(0 <= loss < 64, "visibility")
    floor = (1 - loss / 64) ** 64
    return Readout(angle, square, int(10**6 * floor))


def support(tree, start, blocked):
    """Three balancing places on the moving end's side of the first cut."""
    s = tree.copy()
    s.remove_nodes_from(blocked)
    dist = nx.single_source_shortest_path_length(s, start)
    return sorted(set(dist) - {start}, key=lambda v: (dist[v], v))[:3]


def reference(graph, path, stock, tilt=None):
    """Start on an empty track. Keep every balancing carrier off the track."""
    held = support(graph, path[0], path[1:])
    check(len(held) == 3, "balancing places")
    side = graph.subgraph(held + [path[0]])
    tree = nx.Graph(pairwise(path))
    tree.add_edges_from(nx.bfs_edges(side, path[0], sort_neighbors=sorted))
    labels = dict.fromkeys(tree, 0)
    labels.update(zip(held, [1, 2, 3] if stock == 5 else [2, 3, 5], strict=True))
    labels[path[0]] = stock
    labels[path[-1]] = 4
    initial = fields(tree, labels)
    check(not any(initial[tuple(sorted(e))] for e in pairwise(path)), "clear path")
    output, d = apply(labels, initial, path_word(path))
    check(
        output[path[-1]] == stock
        and output[path[0]] == 4
        and all(output[u] == labels[u] for u in held),
        "reference return",
    )
    check(
        all(initial[e] + d.get(e, 0) == x for e, x in fields(tree, output).items()),
        "endpoint signs",
    )
    return held, d, compare(initial, d, tilt)


def calibration(graph, edges, tilt=None):
    """Resolve a quadratic coefficient and a linear phase on each used edge."""
    beta = {}
    rows = []
    for a, b in edges:
        path = [a, b] if len(support(graph, a, [b])) == 3 else [b, a]
        held, d, c = reference(graph, path, 5, tilt)
        _, t, p = reference(graph, path, 1, tilt)
        sign = 1 if path[0] == a else -1
        check(d == {(a, b): 3 * sign} and t == {(a, b): -sign}, "calibrator impulses")
        g = -(c.phase + 3 * p.phase) / 12
        beta[a, b] = sign * (p.phase + g)
        check(g == F(1, 108), "action unit")
        rows.append([*path, held, str(c.phase), str(p.phase)])
    check(
        all(beta[e] == (tilt or {}).get(e, 0) for e in edges), "electric linear phase"
    )
    return beta, rows
