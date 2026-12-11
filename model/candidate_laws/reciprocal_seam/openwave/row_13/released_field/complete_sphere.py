"""Compare static electric work on the complete enrolled Level 1 sphere."""

import argparse
from fractions import Fraction
from hashlib import sha256
from itertools import combinations
import json
from pathlib import Path

import networkx as nx
import numpy as np
import sympy as sp
from sympy.polys.matrices import DomainMatrix

from ...row_12.closed_components.measure import ABSENT, MANIFESTS, fetch_inputs, require

HERE = Path(__file__).resolve().parent
SCALE = 10**8


def enrollment(archive):
    manifest, raw = fetch_inputs(archive, "level1")
    n = manifest["owners"]
    adjacent = np.frombuffer(raw["neighbors.u32"], "<u4").reshape(n, 3)
    reverse = np.frombuffer(raw["reverse.u8"], "u1").reshape(n, 3)
    rows = np.frombuffer(raw["rows.u8"], "u1").reshape(n, 48)
    electric = np.frombuffer(raw["electric.i8"], "i1").reshape(n, 8)
    graph = nx.Graph()
    graph.add_nodes_from(range(n))
    for i, peers in enumerate(adjacent):
        for pin, peer in enumerate(peers):
            j = int(peer)
            back = int(reverse[i, pin])
            require(adjacent[j, back] == i and reverse[j, back] == pin, "Reverse")
            enrolled = bool(int(rows[i, 7]) & 1 << pin and int(rows[j, 7]) & 1 << back)
            require(
                enrolled
                == (electric[i, pin] != ABSENT)
                == (electric[j, back] != ABSENT),
                "Enrollment",
            )
            if enrolled:
                require(
                    int(electric[i, pin]) == -int(electric[j, back]),
                    "Facing electric records",
                )
                graph.add_edge(i, j)
    require(nx.is_connected(graph), "Incomplete component")
    return graph


def balanced(colour, lower):
    return tuple(sorted(map(int, colour))), tuple(sorted(map(int, lower)))


def charges(config, n):
    c, w = config
    require(
        len(set(c + w)) == len(c + w) and len(c) == 3 * len(w),
        "Overlapping or unbalanced preparation",
    )
    q = np.zeros(n, dtype=np.int64)
    q[list(c)] = 1
    q[list(w)] = -3
    return q


class Meter:
    def __init__(self, graph):
        self.graph = graph
        self.n = len(graph)
        matrix = sp.Matrix(nx.laplacian_matrix(graph, nodelist=range(self.n)).toarray())
        numerator, den = DomainMatrix.from_Matrix(matrix[1:, 1:]).inv_den()
        self.den = int(den)
        self.exact = np.zeros((self.n, self.n), dtype=object)
        self.exact[1:, 1:] = np.array(numerator.to_Matrix().tolist(), dtype=object)
        self.exact = np.vectorize(int, otypes=[object])(self.exact)
        self.rounded = np.array(
            (2 * SCALE * self.exact + self.den) // (2 * self.den), dtype=np.int64
        )
        require(
            np.all(
                abs(2 * (self.rounded.astype(object) * self.den - SCALE * self.exact))
                <= self.den
            ),
            "Electric response enclosure",
        )

    def work(self, config):
        c, w = config
        sites = list(c + w)
        v = np.array([1] * len(c) + [-3] * len(w), dtype=object)
        return Fraction(int(v @ self.exact[np.ix_(sites, sites)] @ v), 18 * self.den)

    def certificate(self, config):
        q = charges(config, self.n)
        edges = sorted(tuple(sorted(edge)) for edge in self.graph.edges)
        incidence = sp.zeros(self.n, len(edges))
        for k, (a, b) in enumerate(edges):
            incidence[a, k], incidence[b, k] = 1, -1
        potential = sp.Matrix((self.exact @ q).tolist()) / self.den
        gradient = incidence.T * potential
        require(incidence * gradient == sp.Matrix(q.tolist()), "Divergence")
        tree = nx.minimum_spanning_tree(self.graph)
        edge_index = {e: i for i, e in enumerate(edges)}
        cyclic = [e for e in edges if not tree.has_edge(*e)]
        cycles = sp.zeros(len(edges), len(cyclic))

        def path(flow, visited, column, sign):
            for x, y in zip(visited, visited[1:]):
                e = tuple(sorted((x, y)))
                flow[edge_index[e], column] += sign if e == (x, y) else -sign

        for j, (a, b) in enumerate(cyclic):
            path(cycles, [a, b] + nx.shortest_path(tree, b, a)[1:], j, 1)
        supply = sp.zeros(len(edges), 1)
        for a in np.flatnonzero(q):
            path(supply, nx.shortest_path(tree, int(a), 0), 0, int(q[a]))
        require(
            incidence * supply == sp.Matrix(q.tolist())
            and incidence * cycles == sp.zeros(self.n, len(cyclic)),
            "Cycle basis",
        )
        relaxed = supply - cycles * (cycles.T * cycles).inv() * cycles.T * supply
        require(
            relaxed == gradient and cycles.T * gradient == sp.zeros(len(cyclic), 1),
            "Tree-flow projection or curl",
        )
        work = self.work(config)
        require(
            gradient.dot(gradient) / 18
            == sp.Rational(work.numerator, work.denominator),
            "Electric work",
        )
        return {
            "colour": config[0],
            "lower_including_reference": config[1],
            "work": str(work),
            "work_decimal": round(float(work), 10),
            "verified_facing_seams": len(edges),
            "independent_closed_turns_zero": len(cyclic),
        }


class Minimum:
    """Resolve all near minimizers exactly, using a half-unit error on every rounded Green entry."""

    def __init__(self, meter):
        self.meter = meter
        self.value = self.config = None
        self.tested = 0

    def add(self, values, config_at, l1=12):
        self.tested += len(values)
        if not len(values):
            return
        lowest = int(values.min())
        error = l1 * l1 // 2
        if self.value is not None and Fraction(lowest - error, 18 * SCALE) > self.value:
            return
        for i in np.flatnonzero(values <= lowest + 2 * error):
            config = config_at(int(i))
            value = self.meter.work(config)
            if self.value is None or (value, config) < (self.value, self.config):
                self.value, self.config = value, config

    def report(self):
        return {
            "placements_compared": self.tested,
            "work": str(self.value),
            "decimal": round(float(self.value), 10),
            "colour": self.config[0],
            "lower_including_reference": self.config[1],
        }


def supports(graph, depth):
    out = {1: [(i,) for i in graph]}
    for k in range(2, depth + 1):
        out[k] = sorted(
            {
                tuple(sorted(s + (j,)))
                for s in out[k - 1]
                for i in s
                for j in graph[i]
                if j not in s
            }
        )
    return {k: np.array(v) for k, v in out.items()}


def quadratics(green, sites, amounts):
    vals = np.zeros(len(sites), np.int64)
    for i, q in enumerate(amounts):
        vals += q * q * green[sites[:, i], sites[:, i]]
        for j, p in enumerate(amounts[:i]):
            vals += 2 * q * p * green[sites[:, i], sites[:, j]]
    return vals


def whole_daughters(m, leaves):
    triples = np.array(list(combinations(range(m.n), 3)))
    base = quadratics(m.rounded, triples, [1] * 3)
    all_sites, at_leaf = Minimum(m), {s: Minimum(m) for s in leaves}
    for j in range(m.n):
        valid = np.flatnonzero((triples != j).all(axis=1))
        vals = (
            base[valid]
            + 9 * m.rounded[j, j]
            - 6 * m.rounded[triples[valid], j].sum(axis=1)
        )

        def config(k):
            return balanced(triples[valid[k]], [j])

        all_sites.add(vals, config, 6)
        if j in at_leaf:
            at_leaf[j].add(vals, config, 6)
    return all_sites, at_leaf


def connected(m, sites, spectator):
    best = Minimum(m)
    fixed = [] if spectator is None else [spectator]
    if fixed:
        sites = sites[(sites != spectator).all(axis=1)]
    for lower in combinations(range(sites.shape[1]), 2 - len(fixed)):
        colour = [i for i in range(sites.shape[1]) if i not in lower]
        qs = [(-3 if i in lower else 1) for i in range(sites.shape[1])]
        vals = quadratics(m.rounded, sites, qs)
        if fixed:
            vals += 9 * m.rounded[spectator, spectator] - 6 * (
                m.rounded[sites, spectator] @ qs
            )
        best.add(
            vals,
            lambda k: balanced(sites[k, colour], list(sites[k, list(lower)]) + fixed),
        )
    return best


def fragments(m, groups, spectator):
    """Matched connected fragments at each nearest material separation, including unpinned third colours."""
    first = [(tuple(x for x in row if x != w), (w,)) for row in groups[4] for w in row]
    second = first if spectator is None else [(tuple(row), ()) for row in groups[3]]
    left = [balanced(*v) for v in first if spectator not in v[0] + v[1]]
    right = [balanced(*v) for v in second if spectator not in v[0] + v[1]]

    def stocks(panel):
        q = np.zeros((len(panel), m.n), dtype=np.int64)
        for i, (c, w) in enumerate(panel):
            q[i, list(c)] = 1
            q[i, list(w)] = -3
        return q

    qa, qb = stocks(left), stocks(right)
    if spectator is not None:
        qb[:, spectator] = -3
    va, vb = qa @ m.rounded, qb @ m.rounded
    eb = (qb * vb).sum(axis=1)
    da = nx.floyd_warshall_numpy(m.graph, nodelist=list(range(m.n))).astype(np.int16)
    ends = np.array([v[0] + v[1] for v in right])
    best = {}
    for i, (c, w) in enumerate(left):
        d = da[list(c + w)].min(axis=0)[ends].min(axis=1)
        vals = int(qa[i] @ va[i]) + eb + 2 * (qb @ va[i])
        for distance in set(d.tolist()) - {0}:
            compatible = np.flatnonzero(d == distance)

            def config(k):
                c2, w2 = right[compatible[k]]
                return balanced(
                    c + c2, w + w2 + (() if spectator is None else (spectator,))
                )

            if distance not in best:
                best[distance] = Minimum(m)
            best[distance].add(vals[compatible], config)
    return best


def moved_stock(m, intact, spectator):
    initial = charges(intact.config, m.n)
    out = {}
    for a in np.flatnonzero(initial):
        if a == spectator:
            continue
        for b in np.flatnonzero(initial == 0):
            c, w = [list(t) for t in intact.config]
            side = c if initial[a] == 1 else w
            side.remove(a)
            side.append(b)
            config = balanced(c, w)
            connected_sites = set(c + w) - {spectator}
            categories = ["any single displacement"]
            if m.graph.has_edge(a, b):
                categories.append("one booked neighbouring swap")
            if not nx.is_connected(m.graph.subgraph(connected_sites)):
                categories.append("split material support")
            for label in categories:
                val = m.work(config)
                if label not in out or (val, int(a), int(b)) < out[label][:3]:
                    out[label] = (val, int(a), int(b), config)
    report = {
        k: {
            "initial": a,
            "destination": b,
            "relaxed_work": str(val),
            "relaxed_change": str(val - intact.value),
            "relaxed_change_decimal": round(float(val - intact.value), 10),
        }
        for k, (val, a, b, _) in out.items()
    }
    record = report["one booked neighbouring swap"]
    a, b = record["initial"], record["destination"]
    potential = m.exact @ initial
    flux = Fraction(int(potential[a] - potential[b]), m.den)
    increment = -int(initial[a])
    change = ((flux + increment) ** 2 - flux**2) / 18
    require(
        change >= Fraction(record["relaxed_change"]),
        "Booking below electrostatic minimum",
    )
    record.update(
        {
            "facing_flux_before_raw": str(flux),
            "facing_flux_after_raw": str(flux + increment),
            "actual_booked_work_change": str(change),
            "actual_booked_change_decimal": round(float(change), 10),
        }
    )
    return report


def run(archive):
    graph = enrollment(archive)
    leaves = sorted(i for i in graph if graph.degree(i) == 1)
    meter = Meter(graph)
    groups = supports(graph, 8)
    daughter, held = whole_daughters(meter, leaves)
    result = {}
    for spectator in [None, *leaves]:
        intact = connected(meter, groups[8 if spectator is None else 7], spectator)
        free = (
            daughter.value + (daughter if spectator is None else held[spectator]).value
        )
        split = fragments(meter, groups, spectator)
        closest = min((v.value, k, v) for k, v in split.items() if k >= 2)
        result[
            "neutral" if spectator is None else f"charged with reference {spectator}"
        ] = {
            "connected": intact.report(),
            "independent_copies_minus_connected": str(free - intact.value),
            "copies_margin_decimal": round(float(free - intact.value), 10),
            "separated_minus_connected": str(closest[0] - intact.value),
            "same_sphere_margin_decimal": round(float(closest[0] - intact.value), 10),
            "fragment_minimum_by_hops": {
                str(k): v.report() for k, v in sorted(split.items())
            },
            "independent_flow_checks": [
                meter.certificate(intact.config),
                meter.certificate(closest[2].config),
            ],
            "one_stock_displacements": moved_stock(meter, intact, spectator),
        }
    return {
        "release": "20261203-electric-seams-v1",
        "manifest_sha256": MANIFESTS["level1"],
        "protocol_sha256": sha256((HERE / "PROTOCOL.md").read_bytes()).hexdigest(),
        "owners": len(graph),
        "enrolled_seams": len(graph.edges),
        "leaves": leaves,
        "connected_support_counts": {str(k): len(v) for k, v in groups.items()},
        "weak_unit_raw": 3,
        "energy_unit": "squared electric weak units divided by two",
        "rounding_denominator": SCALE,
        "independent_neutral_daughter": daughter.report(),
        "independent_charged_daughter_by_reference": {
            str(s): v.report() for s, v in held.items()
        },
        "arms": result,
    }


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--archive", type=Path, required=True)
    cli.add_argument("--write", action="store_true")
    opts = cli.parse_args()
    data = json.loads(json.dumps(run(opts.archive)))
    out = HERE / "complete-sphere.json"
    if opts.write:
        out.write_text(json.dumps(data, indent=2) + "\n")
    else:
        require(data == json.loads(out.read_bytes()), "Sphere comparison differs")
    for label, v in data["arms"].items():
        print(
            label,
            v["copies_margin_decimal"],
            v["same_sphere_margin_decimal"],
            v["one_stock_displacements"],
        )
