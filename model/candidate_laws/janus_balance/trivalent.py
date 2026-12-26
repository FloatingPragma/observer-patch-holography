"""An all-contact test for the Janus Balance product of local responses."""

from itertools import combinations

from flint import arb, ctx
import networkx as nx

from .support import edges


def score_bound(graph, strength=None):
    """Lower bound for the proposed log reference, including both parities."""
    if (graph.is_directed() or graph.is_multigraph() or not graph
            or nx.number_of_selfloops(graph) or not nx.is_connected(graph)
            or any(d != 3 for _, d in graph.degree)):
        raise ValueError("Expected a simple connected trivalent graph")
    # Two distinct length-two paths with the same ends spoil the fourth moment.
    seen = set()
    for i in graph:
        for j, k in combinations(graph[i], 2):
            pair = frozenset((j, k))
            if pair in seen:
                raise ValueError("Four-cycle in the proposed graph")
            seen.add(pair)
    with ctx.workprec(160):
        root = arb(5).sqrt()
        h = (1/root).atanh() if strength is None else arb(strength)
        if not h > 0:
            raise ValueError("Expected a positive strength")
        q = (h * arb(3).sqrt()).tanh() ** (len(graph)//2)
        return (h*root).tanh()/root - q/(3*h*(1-q))


if __name__ == "__main__":
    for level in (0, 1):
        chart = nx.Graph(list(edges(level)))
        print(len(chart), chart.number_of_edges(), score_bound(chart))
