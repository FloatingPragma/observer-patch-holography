"""Price two disjoint rearrangements on the same registered preparation."""

import argparse
from fractions import Fraction as F
from itertools import combinations, product
from math import cos, sin
import json
import networkx as nx
import numpy as np
from .spectrum import HERE, acquire
from ..first_change.minimum import c, families
from ....electric import CHARGE_THIRDS as Q, repair_terms, swap_term


def opposite_result(m, entries, bank):
    L = nx.laplacian_matrix(m.graph, nodelist=range(80)).toarray()
    ids = {}
    sizes = {}
    for op in entries["controls"]:
        if op["width"] != 4:
            continue
        i, j = op["centres"]
        branch = L[:, i] - L[:, j]
        hit = np.where(
            (np.sort(bank + branch, axis=1) == np.sort(bank, axis=1)).all(axis=1)
        )[0]
        assert len(hit) == op["count"]
        sizes[(i, j)] = [int(x) for x in hit]
        ids[(i, j)] = set(map(int, np.flatnonzero(branch)))
    assert sum(map(len, sizes.values())) == sum(
        count for w, z, count in entries["changes"] if w == 4
    )
    rows = []
    for left, right in combinations(sizes, 2):
        if ids[left] & ids[right]:
            continue
        both = sorted(set(sizes[left]) & set(sizes[right]))
        for n in both:
            q = bank[n]
            delta = sum((L[:, i] - L[:, j] for i, j in (left, right)))

            def price(q):
                return int(q @ m.exact @ q)

            assert (
                price(q + delta) == price(q)
                or int(price(q + delta) - price(q)) == 2 * m.den
            )

        def signed(g):
            i, j = g
            v = L[:, i] - L[:, j]
            amount = {int(2 * (q[i] - q[j]) + v[i] - v[j]) for q in bank[sizes[g]]}
            assert len(amount) == 1
            return amount.pop()

        rows.append(
            dict(
                left=left,
                right=right,
                work18=signed(left) + signed(right),
                both=both,
                left_only=len(sizes[left]) - len(both),
                right_only=len(sizes[right]) - len(both),
            )
        )
    return rows


def route(m, q, pair):
    i, j = pair
    v = np.eye(80, dtype=int)[i] - np.eye(80, dtype=int)[j]
    T = nx.Graph(sorted((a, b) for a, b in m.graph.edges if v[a] != v[b]))
    assert nx.is_tree(T) and T.number_of_edges() == 4
    nodes = sorted(T)
    # Choose one fixed permutation on each tested local charge pattern.
    goal = q + nx.laplacian_matrix(m.graph, nodelist=range(80)).toarray() @ v
    src = q.copy()
    steps = []
    for a in nodes:
        if src[a] == goal[a]:
            continue
        b = next(b for b in nodes if b > a and src[b] == goal[a])
        path = nx.shortest_path(T, a, b)
        edges = list(zip(path, path[1:]))
        steps.extend(edges + edges[-2::-1])
        src[a], src[b] = src[b], src[a]
    assert np.array_equal(src, goal)
    return [tuple(sorted(e)) for e in steps]


def turn(s, edges, links):
    for a, b in edges:
        k = (a, b)
        out = swap_term(s[a], s[b], links[k])
        s[a], s[b], links[k] = out.left, out.right, out.flux
    return {e: x for e, x in links.items() if x}


def verify_route(m, pairs, n):
    s = [0] * 80
    for i, x in zip((*c.PATH, c.PROBE), c.word(c.KEYS[n], 0), strict=True):
        s[i] = int(x)
    q = np.array([Q[x] for x in s])
    routes = [route(m, q, pair) for pair in pairs]
    edges = sorted(tuple(sorted(e)) for e in m.graph.edges)
    report = []
    for group, pay in zip([[0], [1], [0, 1]], [1, -1, 0], strict=True):
        steps = [a for i in group for a in routes[i]]
        stock = s[:]
        f = dict.fromkeys(edges, 0)
        net = turn(stock, steps, f)
        phi = np.zeros(80, dtype=int)
        for i in group:
            u, v = pairs[i]
            phi[u] = 1
            phi[v] = -1
        assert all(f[a, b] == phi[a] - phi[b] for a, b in edges)
        after = np.array([Q[x] for x in stock])
        price = int(after @ m.exact @ after - q @ m.exact @ q)
        assert F(price, m.den) == pay
        assert pay == 2 * int(q @ phi) + sum(t * t for t in net.values())
        assert len(net) == 4 * len(group)
        changed = [i for i, (x, y) in enumerate(zip(s, stock)) if x != y]
        report.append(
            dict(
                work18=pay,
                sites=changed,
                start=[s[i] for i in changed],
                end=[stock[i] for i in changed],
                shifts=[[a, b, int(x)] for (a, b), x in net.items()],
            )
        )
        assert not turn(stock, reversed(steps), f) and s == stock
    return dict(index=n, routes=routes, changes=report)


def compute(mounted=False):
    m, bank = families(mounted)
    path = HERE.parent / "first_change" / "result.json"
    source = json.loads(path.read_bytes())
    answers = {k: opposite_result(m, source["families"][k], X) for k, X in bank.items()}
    controls = []
    for a, b in product(range(6), repeat=2):
        (r,) = repair_terms(a, b)
        assert (r.left, r.right, r.flux) == (a, b, 0)
    for a, b in [(0, 6), (6, 0)]:
        controls.append(sorted(set(t.flux for t in repair_terms(a, b))))
    assert controls == [[-3, 0], [0, 3]]
    seen = set()
    records = []
    for name, rows in answers.items():
        for r in rows:
            if r["work18"] or not r["both"]:
                continue
            assert name == "14_neutral"
            for n in r["both"]:
                assert n not in seen
                seen.add(n)
                records.append(verify_route(m, [r["left"], r["right"]], n))
    assert len(seen) == 6
    weights = []
    for duty in (1, 2):
        w = c.weight(duty)
        assert sum(w.values()) == 1
        prob = sum(w[c.KEYS[i]] for i in seen)
        weights.append(dict(duty=duty, eligible_floor_1e12=int(prob * 10**12)))
    appointments = []
    for n in acquire.WAITS:

        def pointer(price):
            t = -n * price / 108
            return [round((1 + cos(t)) / 2, 12), round((1 + sin(t)) / 2, 12)]

        appointments.append(
            dict(
                n=n,
                take=pointer(1),
                give=pointer(-1),
                joint=pointer(0),
                idle=pointer(0),
                marked=[0.5, 0.5],
            )
        )
    return dict(
        manifest_sha256=source["manifest_sha256"],
        parent_sha256=acquire.digest(path),
        quiet=36,
        strict=controls,
        pairs=answers,
        records=records,
        weights=weights,
        appointments=appointments,
    )


if __name__ == "__main__":
    cli = argparse.ArgumentParser()
    cli.add_argument("--archive", action="store_true")
    cli.add_argument("--write", action="store_true")
    args = cli.parse_args()
    out = json.dumps(compute(args.archive), indent=2) + "\n"
    path = HERE / "match.json"
    if args.write:
        path.write_text(out)
    assert path.read_text() == out
    print("Disjoint prices and signed routes checked.")
