"""Sharp positive clock ratios compatible with strictly ordered signed events."""

from fractions import Fraction
from graphlib import CycleError, TopologicalSorter
from itertools import permutations


def clock_interval(edges, groups):
    """Return the open interval for period(A)/period(B), or None if infeasible.

    Each group has an independent real phase. Its ordered events are consecutive
    marks of its clock. The signed events used as marks must be distinct across
    groups. A shared event would impose an equality, which can give singleton
    or closed feasible sets outside this API. Unmarked events have free dates.
    """
    keys = list(groups)
    kinds = [kind for _, kind in keys]
    if any(kind not in ("A", "B") for kind in kinds):
        raise ValueError("Clock groups must use source labels A or B")

    parents = {}
    for first, last in edges:
        parents.setdefault(first, set())
        parents.setdefault(last, set()).add(first)
    marks = {}
    for group, key in enumerate(keys):
        previous = None
        for ordinal, event in enumerate(groups[key]):
            if event in marks:
                if marks[event][0] == group:
                    return None  # A positive period cannot revisit the same event.
                raise ValueError("One event cannot label two clock groups")
            marks[event] = group, ordinal
            earlier = parents.setdefault(event, set())
            if ordinal:
                earlier.add(previous)
            previous = event

    # For a reachable pair at ordinals i, j we need phase_h - phase_g >
    # i * period_g - j * period_h. At a target only the latest reachable
    # ordinal of each source group can bind, because both periods are positive.
    latest = {}
    weights = {}
    try:
        order = tuple(TopologicalSorter(parents).static_order())
    except CycleError:
        return None
    for event in order:
        prior = [-1] * len(keys)
        for parent in parents[event]:
            for group, ordinal in enumerate(latest[parent]):
                prior[group] = max(prior[group], ordinal)
        if event in marks:
            target, j = marks[event]
            for source, i in enumerate(prior):
                if i < 0:
                    continue
                slope = (i if kinds[source] == "A" else 0) - (
                    j if kinds[target] == "A" else 0
                )
                offset = (i if kinds[source] == "B" else 0) - (
                    j if kinds[target] == "B" else 0
                )
                prices = weights.setdefault((source, target), {})
                if slope not in prices or prices[slope] < offset:
                    prices[slope] = offset
            prior[target] = max(prior[target], j)
        latest[event] = prior

    # Strict phase differences are feasible exactly when every simple cycle
    # sums to a negative value. A small uniform slack then turns this into a
    # non-strict difference system with no positive circuit. Compatible dates
    # on the marks extend to the whole finite DAG by interpolation.
    lower, upper = Fraction(0), None
    for length in range(1, len(keys) + 1):
        for cycle in permutations(range(len(keys)), length):
            if cycle[0] != min(cycle):
                continue  # One copy per rotation, both directions when distinct.
            legs = list(zip(cycle, cycle[1:] + cycle[:1], strict=True))
            if any(leg not in weights for leg in legs):
                continue
            # For each total coefficient of r only its largest constant can
            # tighten the interval. This avoids expanding all parallel edges.
            totals = {0: 0}
            for leg in legs:
                next_totals = {}
                for a, b in totals.items():
                    for c, d in weights[leg].items():
                        slope, offset = a + c, b + d
                        if slope not in next_totals or next_totals[slope] < offset:
                            next_totals[slope] = offset
                totals = next_totals
            for slope, offset in totals.items():
                if slope == 0:
                    if offset >= 0:
                        return None
                else:
                    bound = Fraction(-offset, slope)
                    if slope < 0:
                        lower = max(lower, bound)
                    elif upper is None or bound < upper:
                        upper = bound
            if upper is not None and lower >= upper:
                return None
    return lower, upper


if __name__ == "__main__":
    # Two epochs of the A clock fall strictly between B marks 0 and 3, and
    # strictly enclose B marks 1 and 2. Adding an unmarked intermediary makes
    # the lower bound rely on reachability beyond direct marked covers.
    a, b = (1, "A"), (2, "B")
    example = {a: ["a0", "a1"], b: ["b0", "b1", "b2", "b3"]}
    path = ["b0", "a0", None, "b1", "b2", "a1", "b3"]
    assert clock_interval(zip(path, path[1:]), example) == (Fraction(1), Fraction(3))
    assert clock_interval([], example) == (Fraction(0), None)
    assert clock_interval([("a1", "a0")], example) is None
    assert clock_interval([("x", "y"), ("y", "x")], {}) is None
    # No pair of groups alone binds this ratio. The four-link circuit gives
    # 3 - 2r < 0. Removing any of the cross-group links frees the ratio.
    four = {
        (1, "A"): ["a0", "a1"],
        (1, "B"): ["b0", "b1", "b2", "b3"],
        (2, "A"): ["u0", "u1"],
        (2, "B"): ["v0"],
    }
    links = [("a0", "b0"), ("b3", "u1"), ("u0", "v0"), ("v0", "a1")]
    assert clock_interval(links, four) == (Fraction(3, 2), None)
    for i in range(len(links)):
        assert clock_interval(links[:i] + links[i + 1 :], four) == (Fraction(0), None)
    print("Sharp rational bounds, free phases and causal cycle checks passed.")
