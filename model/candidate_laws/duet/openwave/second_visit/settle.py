"""Every sampled prefix extends to settlement and comparable journals almost surely."""

from collections import defaultdict, deque
from itertools import product

import numpy as np

from model.candidate_laws.duet import candidate as law
from model.candidate_laws.duet.openwave.calorimeter.flight import apparatus


def key(sim):
    return sim.load.tobytes(), sim.reserve2.tobytes(), sim.electric.tobytes()


def panel(s):
    graph, adj, diameter = apparatus()
    load = np.ones(20, int)
    load[0] += s
    load[[1, 4, 15, 16]] -= s
    sim = law.ExponentialRepair(load, *graph)
    sim.reserve2[:] = 6
    sim.reserve2[[0, 6]] = 7
    sim.energy2 = sim.total()
    offers = [
        law.Opportunity(kind, i, bit)
        for kind in ("load", "reserve")
        for i, bit in product(range(30), range(2))
    ]
    parents = defaultdict(set)
    initial = key(sim)
    todo = deque([initial])
    seen = {initial}
    flags = set()
    blank = 0
    while todo:
        state = todo.popleft()
        load, q, e = [np.frombuffer(x, dtype=int) for x in state]
        assert max(abs(sim.cycles.T @ e)) <= 1
        # Thus every face setting is inert. A refusal is a self-loop
        # for these integer records, though it changes the hand.
        if not e.any():
            assert np.array_equal(load, sim.initial) and q.sum() == 122
            blank += 1
        else:
            assert e @ e == 1 and (q == 6).all()
        for op in offers:
            sim.load[:], sim.reserve2[:], sim.electric[:] = load, q, e
            rec = sim.apply(op)
            if rec["outcome"] == "strict":
                assert max(abs(sim.cycles.T @ sim.electric)) <= 2
                assert set(sim.load - 1) == {0, -s}
                if state not in flags:
                    assert law.sphere._consent(sim.load, np.array(adj).T, diameter) == (
                        1 if s > 0 else 2
                    )
                flags.add(state)
            elif rec["before"] != rec["after"]:
                after = key(sim)
                parents[after].add(state)
                if after not in seen:
                    todo.append(after)
                    seen.add(after)
    # Work back from an approved cancellation. All edges checked use
    # positive offer and approval probabilities uniformly over the hands.
    distance = {node: 1 for node in flags}
    todo.extend(flags)
    while todo:
        node = todo.popleft()
        for prior in parents[node]:
            if prior not in distance:
                distance[prior] = distance[node] + 1
                todo.append(prior)
    assert distance.keys() == seen
    assert blank == 210
    journal = [1 << j for j in range(20)]
    for _ in range(diameter):
        journal = [
            m | journal[i] | journal[j] | journal[k]
            for m, (i, j, k) in zip(journal, adj, strict=True)
        ]
    assert set(journal) == {(1 << 20) - 1}
    return dict(
        blank=blank,
        away=len(seen) - blank,
        can_cancel=len(flags),
        longest_shortest=max(distance.values()),
        delivery_rounds=diameter,
    )


def verify():
    if not __debug__:
        raise RuntimeError("Use assertions")
    stats = panel(1)
    assert stats == panel(-1)
    return stats


if __name__ == "__main__":
    print(verify())
