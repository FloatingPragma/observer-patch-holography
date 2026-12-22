"""A probe's own first two contacts discriminate the other sign under free offers."""

from fractions import Fraction
from itertools import product
import json
from pathlib import Path

import numpy as np

from .. import candidate as duet
from ..quantum.instrument import Branch, event
from ..receipts import same
from .release import touch

RECEIPT = Path(__file__).with_suffix(".json")
ROUTE = (6, 0, 1, 2)  # probe, source, test neighbour, source destination
X = Fraction(13, 1200)
TAGS = (0, 3, 4)


def check(a, b):
    np.testing.assert_allclose(a, b, atol=1e-12, rtol=0)


def opening(graph, route, source_sign, probe_sign, extra=0):
    p, a, b, c = route
    loads = np.ones(20, int)
    loads[p], loads[a] = 1 + probe_sign, 1 + source_sign
    law = duet.ExponentialRepair(loads, *graph)
    law.reserve2[:] = duet.MINIMUM2
    law.reserve2[[a, b]] += 2
    law.reserve2[[p, c]] += 1
    law.reserve2[c] += extra
    law.energy2 = law.total()
    law.hands[:] = np.eye(5)[4]
    return law


def move(law, source, destination, sign):
    pair = tuple(sorted((source, destination)))
    return event(law, pair, int((destination == pair[0]) == (sign > 0)))


def path_orders(route):
    p, a, b, c = route
    return (((a, b), (b, c), (p, a), (a, b)), ((a, b), (p, a), (b, c), (a, b)))


def setting_weight(law, word):
    weight = Fraction(1)
    for k in range(len(word)):
        pending = {h for pair in word[k:] for h in pair}
        weight *= X / touch(law, pending)
    return weight


def source_step(law, source, destination, sign, tag):
    op = move(law, source, destination, sign)
    row, replies = law.compare(op, Branch((0, 0, 2, tag)))
    assert row["outcome"] == "odd" and row["before"]["electric"] == [0]
    assert law.load[destination] == 1 + sign and replies[-1]["home"] == source
    check(replies[-2]["probabilities"], [2 / 15, 2 / 15, 11 / 15])
    probabilities = np.array(replies[-1]["probabilities"])
    check(probabilities[[1, 2]], 0)
    check(probabilities[0], probabilities[3])
    assert probabilities[4] > 0.9  # all three actual doublet ports
    # Every work branch is scalar on the incoming upper single. Only the
    # terminal phase-tag probability remains after summing the work answers.
    selection = (
        replies[0]["probabilities"][0]
        * replies[1]["probabilities"][0]
        * probabilities[tag]
    )
    return selection


def native_word(graph, route, source_sign, probe_sign, word, tags):
    p, a, b, c = route
    law = opening(graph, route, source_sign, probe_sign)
    mass = 1.0
    launch = None
    for k, (i, j) in enumerate(word):
        if k == 0 or (i, j) == (b, c):
            mass *= source_step(law, i, j, source_sign, tags[0 if k == 0 else 1])
        else:
            op = move(law, i, j, probe_sign)
            row, replies = law.compare(op, Branch((0, 0)))
            mass *= replies[0]["probabilities"][0] * replies[1]["probabilities"][0]
            if (i, j) == (p, a):
                assert row["outcome"] == "odd" and row["before"]["electric"] == [0]
                assert law.load[a] == 1 + probe_sign and law.reserve2[a] == 6
                launch = dict(
                    reserve2_at_arrival=int(law.reserve2[a]), departure_tick=1
                )
            else:
                assert k == len(word) - 1
                expected = (
                    "odd" if source_sign != probe_sign else "insufficient_reserve"
                )
                assert row["outcome"] == expected
                if expected == "odd":
                    assert law.load[b] == 1 + probe_sign and law.reserve2[b] == 7
                else:
                    assert (
                        law.load[a] == 1 + probe_sign and row["before"] == row["after"]
                    )
                # The test reads only the movement of the probe. All receiving
                # single labels on the first and last odd probe moves sum out.
                assert launch is not None
                return float(mass), dict(
                    launch,
                    outcome=expected,
                    terminal_price2=row["after"]["reserve2"],
                    source_departure_observed=False,
                )
    raise AssertionError("Probe word lacked a terminating question")


def family(graph, route, source_sign, probe_sign):
    law = opening(graph, route, source_sign, probe_sign)
    results = []
    for word in path_orders(route):
        address = setting_weight(law, word)
        masses = []
        representative = None
        upper_only_mass = None
        for tags in product(TAGS, repeat=2):
            value, readings = native_word(
                graph, route, source_sign, probe_sign, word, tags
            )
            masses.append(value)
            if tags == (4, 4):
                representative = readings
                upper_only_mass = value
        results.append(
            dict(
                address_match=str(address),
                conditional_sum=sum(masses),
                conditional_upper_tags=upper_only_mass,
                joint_match=float(address) * sum(masses),
                readings=representative,
            )
        )
    check(results[0]["conditional_sum"], results[1]["conditional_sum"])
    matched = sum(row["joint_match"] for row in results)
    return dict(
        source=source_sign,
        probe=probe_sign,
        orders=results,
        clean_branch_union=matched,
        hit_lower_bound=matched if source_sign != probe_sign else 0.0,
    )


def local_obstruction():
    """Given the initial departure and an untouched probe edge, a like writer
    cannot put an opposite unit on the next edge with field cost below five."""
    checked = 0
    for sign, budget, u, v in product((-1, 1), (3, 4), range(-2, 3), range(-2, 3)):
        # u, v are the inward incidence contributions at the source origin.
        if u + v == -sign and u * u + v * v <= budget:
            assert sign * u <= 0
            checked += 1
    return checked


def all_orientations(graph):
    mesh = graph[0]
    adj = [set() for _ in range(mesh.n)]
    for i, j in mesh.pair:
        adj[i].add(int(j))
        adj[j].add(int(i))
    minimum = Fraction(1)
    maximum = Fraction(0)
    count = 0
    checks = 0
    for a in range(mesh.n):
        for p, b in product(sorted(adj[a]), repeat=2):
            if p == b:
                continue
            for c in sorted(adj[b] - {a}):
                route = p, a, b, c
                assert len(set(route)) == 4
                count += 1
                law = opening(graph, route, -1, 1)
                weight = sum(
                    (setting_weight(law, w) for w in path_orders(route)), Fraction(0)
                )
                minimum, maximum = min(minimum, weight), max(maximum, weight)
                # Same proof on all port orientations. Verify all four signed
                # classical witnesses and the largest admissible extra budget.
                for s, t, extra in product((-1, 1), (-1, 1), (0, 3)):
                    trial = opening(graph, route, s, t, extra)
                    for i, j in ((a, b), (b, c), (p, a)):
                        row = trial.apply(move(trial, i, j, t if i == p else s))
                        assert row["outcome"] == "odd" and row["before"][
                            "electric"
                        ] == [0]
                    assert trial.reserve2[a] == 6
                    row = trial.apply(move(trial, a, b, t))
                    assert row["outcome"] == (
                        "odd" if s != t else "insufficient_reserve"
                    )
                    checks += 1
    assert count == 240 and checks == 1920
    # Rigorous arithmetic lower bound for the basic funded openings on every
    # orientation, retaining the two upper tags. gamma>2.5 and e^-x>1-x.
    ready = Fraction(29, 32) ** 2 * Fraction(15, 16) ** 4 * Fraction(31, 32) ** 2
    lower = minimum * ready * Fraction(9, 10) ** 2
    assert lower > Fraction(1, 10**6)
    # With up to three extra halves anywhere except the probe, the same
    # clean route has incoming prices at most 5.5. Every ready probability
    # on its upper inputs exceeds 13/16. Extra work never obstructs the
    # chosen moves. Disjoint earlier offers cannot touch a pending carrier.
    extra_lower = minimum * Fraction(13, 16) ** 8 * Fraction(9, 10) ** 2
    return dict(
        orientations=count,
        classical_controls=checks,
        minimum_address=str(minimum),
        maximum_address=str(maximum),
        rigorous_lower=str(lower),
        rigorous_lower_float=float(lower),
        extra_budget_lower=str(extra_lower),
        extra_budget_lower_float=float(extra_lower),
    )


def absent(graph, sign):
    p, a, b, _ = ROUTE
    law = opening(graph, ROUTE, 0, sign)
    row, _ = law.compare(move(law, p, a, sign), Branch((0, 0)))
    assert row["outcome"] == "odd" and law.reserve2[a] == 6
    blocked, _ = law.compare(move(law, a, b, sign), Branch((0, 0)))
    assert blocked["outcome"] == "insufficient_reserve"
    assert blocked["before"] == blocked["after"]
    return dict(probe=sign, observed_second=blocked["outcome"], all_history_hit=0)


def collect():
    if not __debug__:
        raise RuntimeError("Run with Python assertions enabled")
    graph = duet.graph()
    results = [family(graph, ROUTE, s, t) for s, t in product((-1, 1), repeat=2)]
    check(results[0]["clean_branch_union"], results[3]["clean_branch_union"])
    check(results[1]["hit_lower_bound"], results[2]["hit_lower_bound"])
    controls = all_orientations(graph)
    assert (
        min(results[1]["hit_lower_bound"], results[2]["hit_lower_bound"])
        > controls["rigorous_lower_float"]
    )
    return dict(
        route=list(ROUTE),
        local_integer_cases=local_obstruction(),
        orientation_control=controls,
        preparations=results,
        absent_source=[absent(graph, s) for s in (-1, 1)],
    )


def verify():
    result = collect()
    if not same(result, json.loads(RECEIPT.read_text())):
        raise ValueError("Free probe comparison changed")
    return result


if __name__ == "__main__":
    print(json.dumps(verify(), indent=2))
