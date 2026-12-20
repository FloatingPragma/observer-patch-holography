"""Finite counts and analytic tail bounds. No simulated trajectories or random draws."""

from collections import Counter
from fractions import Fraction
from itertools import permutations
import json
from math import factorial
from pathlib import Path

from flint import arb, ctx

from ...chime import sphere
from ..watch import round_runs

OUT = Path(__file__).with_suffix(".json")
OUTWARD = (1, 0, 4, 7, 17, 12)
RETURN = (12, 11, 10, 15, 5, 1)
# Each rule says that a rank lies strictly between two others.
# A missing upper rank means arrival had strictly positive priority.
BLOCKS = (
    ((0, 7, 12), (0, 3, 7), (7, 8, 12)),
    ((11, 15, 1), (11, 14, 15), (15, 19, 1)),
)
LINKED = (
    ((4, 17), (10, 5)),
    ((None, 6, 4), (4, 16, 17), (None, 16, 10), (10, 6, 5)),
)


def rules(path, neighbors):
    chain = path[1:]
    sides = []
    for k, site in enumerate(chain[:-1]):
        before, after = path[k], path[k + 2]
        (other,) = set(neighbors[site]) - {before, after}
        if 9 in (site, other) or other in (1, 12):
            raise ValueError("side not an ordinary comparison of two starting singles")
        sides.append((None if k == 0 else before, other, after))
    return (chain[::2], chain[1::2]), tuple(sides)


def factors(both):
    """Separate the comparison graph into disjoint rank sets."""
    graph = sphere.adjacency(sphere.sphere(0))
    if set(graph[9]) != {2, 18, 19} or set(OUTWARD) & set(RETURN) != {1, 12}:
        raise ValueError("unexpected geometry")
    if (OUTWARD, RETURN) != (round_runs.OUT, round_runs.BACK):
        raise ValueError("paths changed")
    result = []
    routes = (OUTWARD, RETURN) if both else (OUTWARD,)
    for path, block in zip(routes, BLOCKS[: len(routes)], strict=True):
        if any(b not in graph[a] for a, b in zip(path, path[1:])):
            raise ValueError("missing edge")
        chains, sides = rules(path, graph)
        if chains[0] != block[0] or sides[1::2] != block[1:]:
            raise ValueError("odd block")
        result.append((chains[:1], sides[1::2]))
    linked = [rules(path, graph) for path in routes]
    chains = tuple(order[1] for order, _ in linked)
    sides = tuple(s for _, group in linked for s in group[::2])
    if (chains, sides) != (LINKED[0][: len(routes)], LINKED[1][: 2 * len(routes)]):
        raise ValueError("shared ranks")
    result.append((chains, sides))
    covered = set()
    for chains, sides in result:
        nodes = sorted({x for row in chains + sides for x in row if x is not None})
        if covered.intersection(nodes):
            raise ValueError("rank blocks overlap")
        covered.update(nodes)
        yield nodes, chains, sides


def brakes(rank, chains, sides):
    if any(rank[a] < rank[b] for row in chains for a, b in zip(row, row[1:])):
        return None
    return sum(
        (u is None or rank[u] > rank[v]) and rank[v] > rank[w] for u, v, w in sides
    )


def count(both):
    """Exact probability of the ballot comparisons and the needed side offers."""
    fixed = [int(x) for x in round_runs.Inputs.permutation(None, 20)]
    if sorted(fixed) != list(range(20)):
        raise ValueError("fixed ranking")
    random = Fraction(1)
    controlled = Fraction(1)
    counts = []
    for nodes, chains, sides in factors(both):
        hist = Counter()
        for order in permutations(nodes):
            rank = {site: r for r, site in enumerate(order)}
            n = brakes(rank, chains, sides)
            if n is not None:
                hist[n] += 1
        mass = sum(Fraction(freq, 2**n) for n, freq in hist.items()) / factorial(
            len(nodes)
        )
        actual = brakes(fixed, chains, sides)
        if actual is None:
            raise ValueError("fixed ballot violates order")
        random *= mass
        controlled *= Fraction(1, 2**actual)
        counts.append(
            dict(
                homes=nodes,
                side_counts={str(k): hist[k] for k in sorted(hist)},
                rank_orders=factorial(len(nodes)),
                mass=str(mass),
                fixed_sides=actual,
            )
        )
    return dict(random=random, fixed=controlled), counts


def tail(t):
    return (t / arb(2).sqrt()).erfc() / 2


def report():
    with ctx.workprec(160):
        u = tail(arb(121) / 50 / arb(3).sqrt())
        v = tail(arb(217) / 50 / arb(3).sqrt())
        err = tail(arb(12))
        if not (
            u > arb(8117857) / 10**8
            and v > arb(611046) / 10**8
            and err < arb(2) / 10**33
        ):
            raise ArithmeticError("tail bound")
        result = dict(
            kind="analytic support bound",
            launch_1=str(u),
            launch_12=str(v),
            upper_tail_12=str(err),
            union_18_two_sided=str(36 * err),
        )
        for both, key, bits in [(False, "request", 9), (True, "reply", 15)]:
            weights, blocks = count(both)
            out = dict(blocks=blocks, fair_bits=bits)
            for ballot, mass in weights.items():
                p = (
                    u
                    * (v if both else 1)
                    * mass.numerator
                    / mass.denominator
                    / (2**bits)
                )
                gap = p - 72 * err
                if not gap > 0:
                    raise ArithmeticError("insufficient separation")
                out[ballot] = dict(
                    rank_and_side_mass=str(mass),
                    witness_mass=str(p),
                    gap_lower_bound=str(gap),
                    fair_success_advantage=str(gap / 2),
                    mutual_information_lower_bits=str(gap**2 / (2 * arb(2).log())),
                )
            result[key] = out
        return result


if __name__ == "__main__":
    print(json.dumps(report(), indent=1))
