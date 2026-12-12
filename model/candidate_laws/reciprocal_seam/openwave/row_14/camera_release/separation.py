"""Cost to disconnect at release with no intervening free step or label report."""

from fractions import Fraction as F
from itertools import product
import numpy as np
import json
import sys
import networkx as nx
from .measure import HERE, camera, inventory
from ....electric import swap_term


def matchings(edges):
    if not edges:
        yield ()
        return
    (a, b), *rest = edges
    yield from matchings(rest)
    for tail in matchings([e for e in rest if not {a, b}.intersection(e)]):
        yield ((a, b),) + tail


def test(w, p, g):
    sites = w["sites"]
    probe = w["probe"]
    e = sorted({(min(a, b), max(a, b)) for a in sites for b in g[a] if b != probe})
    tree = g.subgraph(sites + [probe])
    tours = []
    for m in matchings(e):
        x = set(sites)
        for a, b in m:
            if (a in x) != (b in x):
                x ^= {a, b}
        if not nx.is_connected(g.subgraph(x)):
            tours.append(m)
    prices = {edge: F(0) for edge in e}
    disclosed = F(0)
    least = []
    patterns = []
    costs = []
    assignments = []
    for k in product(range(3), repeat=4):
        stocks = {a: 1 for a in sites}
        stocks[probe] = 4 + p
        for i, j in enumerate(k[:3]):
            stocks[sites[3 * i + j]] = 5 if (i == k[3]) == p else 4
        weight = F((1, 4, 1)[k[3]], 162)
        change = {}
        for a, b in e:
            field = 0
            if tree.has_edge(a, b):
                h = tree.copy()
                h.remove_edge(a, b)
                field = sum(
                    ({1: 1, 4: 0, 5: -3}[stocks[z]])
                    for z in nx.node_connected_component(h, a)
                )
            s = swap_term(stocks.get(a, 0), stocks.get(b, 0), field)
            change[a, b] = s.flux**2 - field**2
            prices[a, b] += weight * change[a, b] / 18
        row = [sum(change[z] for z in tour) for tour in tours]
        costs.append(row)
        assignments.append(k)
        patterns.append([stocks[a] for a in sites])
        best = min(row)
        least.append(best)
        disclosed += best * weight / 18
    fixed, tour = min((sum(prices[z] for z in m), m) for m in tours)
    lone = min((prices[m[0]], m) for m in tours if len(m) == 1)
    matrix = np.array(costs, dtype=int)
    adj = np.array(assignments)
    multiplicity = np.array([1, 4, 1])[adj[:, 3]]
    G = np.count_nonzero(adj[:, None] != adj, axis=2) == 1
    # One pointer at 47957863, the target adjacent to the exterior probe.
    # A positive answer moves that site. A negative answer interchanges
    # two sites and moves the third to an exterior vacancy.
    x, y, z = sites[:3]
    assert (x, y) == (47957863, 47957858)
    outside = 47957859 if z == 47957860 else 48006053
    move = [
        tuple(sorted((tuple(sorted((x, y))), tuple(sorted((z, outside)))))),
        ((47957851, x),),
    ]
    indices = [tours.index(v) for v in move]
    colour = np.array([w[0] == 1 for w in patterns])
    assert (colour * multiplicity).sum() == 108
    h = np.where(colour, 3, 1)
    # Same record leaves coherence, independent flips after a sharp record do not.
    registers = {}
    for label, pointer, divisor in [
        ("unsharp", h, 10),
        ("sharp", colour.astype(int), 1),
        ("uninformed", None, 30),
    ]:
        stats = []
        total = F()
        retained = F()
        for i, idx in enumerate(indices):
            if label == "uninformed":
                den = [11, 19][i]
                probs = np.full(81, den)
                amp = np.full_like(G, den, dtype=int)
            else:
                x0 = pointer if i else (4 if divisor == 10 else 1) - pointer
                probs = x0 * x0
                amp = x0[:, None] * x0
            price = matrix[:, idx]
            v = F(int(multiplicity @ (probs * price)), divisor * 162 * 18)
            prob = F(int(multiplicity @ probs), divisor * 162)
            score = F(int((amp * G).sum()), int(probs.sum()))
            assert prob == F(int(probs.sum()), divisor * 81)
            total += v
            retained += prob * score
            stats.append(
                dict(
                    move=move[i],
                    probability=str(prob),
                    mean_given_reply=str(v / prob),
                    weighted_score=str(score),
                    highest_work=str(F(int(price[probs > 0].max()), 18)),
                    positive_mass=str(
                        F(int(multiplicity @ (probs * (price > 0))), divisor * 162)
                    ),
                )
            )
        registers[label] = dict(replies=stats, mean=str(total), score=str(retained))
    assert F(registers["unsharp"]["mean"]) == [F(-1, 60), F(-1, 12)][p]
    assert F(registers["unsharp"]["score"]) == F(112, 15)
    assert F(registers["sharp"]["score"]) == F(20, 3)
    assert F(registers["uninformed"]["mean"]) > 0
    strategy = dict(ask=x, record="Is the reading +1 third?", strategies=registers)
    return dict(
        binary=strategy,
        tested=len(tours),
        fixed=str(fixed),
        moves=tour,
        single=str(lone[0]),
        one=lone[1],
        by_record=str(disclosed),
        nonpositive=sum(v <= 0 for v in least),
        cost_by_contact=[[a, b, str(v)] for (a, b), v in prices.items()],
    )


def run():
    g = inventory(camera.load_camera())
    return [
        {name: test(w, p, g) for p, name in enumerate("NP")}
        for w in json.loads((HERE / "record.json").read_bytes())["layouts"]
    ]


if __name__ == "__main__":
    record = run()
    print("Fixed and conditional comparisons checked on both geometries")
    path = HERE / "separation.json"
    if "--write" in sys.argv:
        path.write_text(json.dumps(record, indent=2) + "\n")
    assert json.loads(path.read_bytes()) == json.loads(json.dumps(record))
