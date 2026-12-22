"""Exhaust the one-source ambiguity of a three-half release on L0."""

from collections import Counter
from copy import deepcopy
from itertools import combinations_with_replacement, pairwise
from math import prod
import numpy as np

from ... import candidate as d
from ...openwave.loop import move
from ...quantum.instrument import Branch, event
from . import release


def classify(sim, pairs, placements, arms):
    """Enumerate all reference bills. A shifted writing affects only its own load bill."""
    assert set((sim.cycles**2).sum(axis=0)) == {5}
    assert abs(sim.cycles).max() == 1
    stock = sim.load.copy()
    signatures = Counter()
    positions = moves = strict = 0
    for arm in [None, *arms]:
        sim.load[:] = stock
        sim.electric.fill(0)
        if arm:
            home, target = arm
            sim.load[home], sim.load[target] = 1, stock[home]
            sim.electric[pairs.index(arm)] = 1 - stock[home]
        n = 1 if arm else 3
        for spare in combinations_with_replacement(range(20), n):
            sim.reserve2.fill(6)
            for i in spare:
                sim.reserve2[i] += 1
            sim.check()
            positions += 1
            for k, (i, j) in enumerate(pairs):
                old = sim.electric[k]
                if sim.load[i] == sim.load[j]:
                    # Quiet turns ignore the writing. No branch can transfer.
                    continue
                bills = [sim.load_branch(k, d) for d in (0, 1)]
                gate = min(min(b[3:]) for b in bills) >= 6
                if k in placements:
                    assert arm and arm[1] in (i, j) and old == 0 and not gate
                    for e in (-1, 1):
                        sim.electric[k] = e
                        test = [sim.load_branch(k, d) for d in (0, 1)]
                        if min(min(b[3:]) for b in test) >= 6:
                            (unwind,) = [b for b in test if b[2] != e]
                            assert unwind[2] == 0 and min(unwind[3:]) >= 7
                            signatures[(k, e)] += 1
                    sim.electric[k] = old
                if not gate:
                    continue
                for x, y, z, p, q in bills:
                    if x == sim.load[i]:
                        assert (x, y, z, p, q) == (
                            sim.load[i],
                            sim.load[j],
                            old,
                            sim.reserve2[i],
                            sim.reserve2[j],
                        )
                    elif x == y:
                        assert not arm and (i, j) == (0, 1) and abs(z) == 1
                        strict += 1
                    else:
                        assert (x, y) == (sim.load[j], sim.load[i])
                        delta = z**2 - old**2
                        assert (p, q) == (
                            sim.reserve2[j] - delta,
                            sim.reserve2[i] - delta,
                        )
                        if arm:
                            assert arm == (i, j) and z == 0
                        else:
                            assert (i, j) in arms and old == 0 and abs(z) == 1
                        moves += 1
    assert (positions, moves, strict) == (1620, 160, 3080)
    assert len(signatures) == 8 and set(signatures.values()) == {20}
    return signatures


def path(adj, start, end):
    queue = [[start]]
    seen = {0, 1, start}
    for route in queue:
        if route[-1] == end:
            return list(pairwise(route))
        for v in sorted(set(adj[route[-1]]) - seen):
            seen.add(v)
            queue.append(route + [v])
    raise ValueError("No route")


def audit():
    if not __debug__:
        raise RuntimeError("Enable assertions")
    graph, adj, bound = release.flight.apparatus()
    pairs = list(map(tuple, graph[0].pair.tolist()))
    assert all(i < j for i, j in pairs)
    sites = {k: h for k, h in enumerate(pairs) if h[0] > 1}
    arms = [(a, b) for a, b in pairs if a <= 1 < b]
    assert len(sites) == 25
    assert set(arms) == {(0, 4), (0, 6), (1, 2), (1, 5)}
    visible = classify(release.opening(3, False), pairs, sites, arms)
    assert len({k for k, _ in visible}) == 8
    assert {(*pairs[k], e) for k, e in visible} == {
        (2, 3, -1),
        (2, 9, -1),
        (3, 4, -1),
        (4, 7, 1),
        (5, 15, -1),
        (5, 19, -1),
        (6, 15, 1),
        (6, 16, 1),
    }
    assert release.Counterturn.load_branch is d.ExponentialRepair.load_branch
    assert release.Counterturn.apply is d.ExponentialRepair.apply

    def ask(sim, op, result, marks=(0, 0), packets=None, ready=None):
        rng = Branch(marks)
        row, replies = sim.compare(op, rng)
        assert row["outcome"] == result
        prob = prod(
            r["probabilities"][j] for r, j in zip(replies, rng.indices, strict=True)
        )
        assert prob > 0
        if ready is not None:
            assert all(r["answer"] == "ready" for r in replies[:2])
            assert abs(prod(r["probabilities"][0] for r in replies[:2]) - ready) < 2e-12
        if packets is not None:
            packets.append(
                (
                    op,
                    sim.actors(op),
                    row["before"]["reserve2"],
                    [r["answer"] for r in replies],
                    result,
                )
            )
        return prob

    def pay(sim, a, b, empty=False, packets=None):
        op = event(sim, sorted((a, b)), int(a > b), "reserve")
        return ask(
            sim, op, "empty_reserve" if empty else "transferred", packets=packets
        )

    # Match the multiset of touched contacts, even across source locations.
    paths = {k: path(adj, a, 4) + path(adj, b, 6) for k, (a, b) in sites.items()}
    requests = {
        k: Counter([sites[k], *(tuple(sorted(e)) for e in route)])
        for k, route in paths.items()
    }
    common = Counter()
    for counts in requests.values():
        common |= counts
    assert common.total() == 40

    def prepare(changed, k, e):
        opening = release.opening(3, changed)
        a, b = sites[k]
        load = opening.load.copy()
        load[a], load[b] = 1 - e, 1 + e
        sim = type(opening)(load, *graph)
        sim.reserve2.fill(6)
        sim.reserve2[1] = 7
        sim.hands[:] = np.eye(5)[4]
        sim.energy2 = sim.total()
        p = ask(sim, event(sim, [a, b], 0), "strict", (0, 0, 2, 2, 4, 4))
        for u, v in paths[k]:
            p *= pay(sim, u, v)
        for u, v in (common - requests[k]).elements():
            if u in (4, 6):
                u, v = v, u
            p *= pay(sim, u, v, empty=True)
        assert p > 0 and sim.total() == opening.total() + 2
        assert sim.electric[k] == e and np.count_nonzero(sim.electric) == 1
        assert np.array_equal(sim.load, opening.load)
        assert np.array_equal(sim.reserve2, opening.reserve2)
        assert np.min(abs(sim.hands[:, 4])) > 1 - 1e-12
        if changed:
            np.testing.assert_allclose(
                sim.axes[[0, 1]], opening.axes[[0, 1]], atol=1e-12
            )
        return sim, p

    joint = np.exp((d.GAMMA - 3) / 8)

    def witness(sim, k, expect):
        (arm,) = [ab for ab in arms if ab[1] in sites[k]]
        home, at = arm
        (out,) = set(sites[k]) - {at}
        sign = 1 - 2 * home
        packets = []
        route = [(1, 0)] if home == 0 else path(adj, 4, at)
        for a, b in route:
            pay(sim, a, b, packets=packets)
        ask(sim, move(sim, home, at, sign), "odd", (0, 0, 2, 4), packets)
        assert sum(at in record[1] for record in packets) == 1 + home
        assert sim.reserve2[at] == sim.reserve2[out] == 6
        probe = move(sim, at, out, sign)
        # Check the three reply pairs in which at least one end waits.
        for marks in ((0, 1), (1, 0), (1, 1)):
            refusal = deepcopy(sim)
            ask(refusal, probe, "waiting", marks)
            assert refusal.reserve2[at] == refusal.reserve2[out] == 6
        probe_records = []
        ask(
            sim,
            probe,
            "odd" if expect else "insufficient_reserve",
            packets=probe_records,
            ready=joint,
        )
        assert probe_records[0][2] == [6, 6]
        # The next question on this edge reports the new prices to both homes.
        request = event(sim, list(sites[k]), 0, "reserve")
        row, _ = sim.compare(request, Branch((1, 1)))
        assert row["outcome"] == "waiting"
        assert row["before"]["reserve2"] == [6 + int(expect)] * 2
        if expect:
            assert sim.reserve2[at] == sim.reserve2[out] == 7
            ask(sim, move(sim, out, at, sign), "odd")
        else:
            assert sim.reserve2[at] == sim.reserve2[out] == 6
        ask(sim, move(sim, at, home, sign), "odd")
        ask(sim, event(sim, [0, 1], 0), "strict")
        assert np.all(sim.load == 1) and max(abs(sim.cycles.T @ sim.electric)) <= 2
        assert d.sphere._consent(sim.load, np.array(adj).T, bound) == 0
        return packets

    owners = [1 << i for i in range(20)]
    for _ in range(bound):
        owners = [
            m | owners[a] | owners[b] | owners[c]
            for m, (a, b, c) in zip(owners, adj, strict=True)
        ]
    assert set(owners) == {(1 << 20) - 1}
    results = {}
    for changed in (False, True):
        chances = []
        openings = {None: release.opening(3, changed)}
        for k in sites:
            for e in (-1, 1):
                sim, p = prepare(changed, k, e)
                chances.append(p)
                openings[k, e] = sim
        checks = 0
        for target in visible:
            records = [
                witness(deepcopy(sim), target[0], target == placement)
                for placement, sim in openings.items()
            ]
            assert all(rows == records[0] for rows in records)
            checks += len(records)
        assert checks == 408
        results["Counterturn" if changed else "Duet"] = dict(
            contacts=common.total(),
            preparation_range=(float(min(chances)), float(max(chances))),
            witnesses=checks,
        )
    return dict(
        preparations=results,
        visible=sorted((*pairs[k], e) for k, e in visible),
        same_as_blank=2 * len(sites) - len(visible),
        approval=float(joint),
    )


if __name__ == "__main__":
    print(audit())
