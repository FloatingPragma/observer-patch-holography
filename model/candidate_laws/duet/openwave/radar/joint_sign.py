"""A symmetric detector comparison for the two responses on moving signs."""

import json
import numpy as np

from ... import candidate as law
from ...quantum.instrument import Branch, event, pair_branches
from ..frames import survey
from . import conjugates, registration, tetrahedron

# The first contact is a transfer. The next nine are holds.
NEAR = ((6, 4), (2, 5))


def path(i):
    c, b = NEAR[i]
    return [(c, i, 1)] + [(i, b, 0)] * 6 + [(i, c, 0)] * 2 + [(i, b, 0)]


def replay(sign, responses, setting, *, follow=False):
    loads = np.ones(20, int)
    loads[6] += sign
    loads[2] -= sign
    sim = law.ExponentialRepair(loads, *survey.GRAPH)
    sim.reserve2[:] = 17
    sim.hands[:] = np.eye(5)[4]
    sim.energy2 = sim.total()
    sim.check()
    for i, response in enumerate(responses):
        q = sign * (1 - 2 * i)
        for h, j, m in path(i):
            sense = q * (1 - 2 * m)
            pair = tuple(sorted((h, j)))
            op = event(sim, pair, int((h < j) == (sense > 0)))
            initial = sim.hands[h].copy()
            row, answers = sim.compare(op, Branch((0, 0)))
            assert row["outcome"] == "odd" and len(answers) == 2 + 2 * m
            holder = j if m else h
            assert sim.load[holder] == 1 + q

            def rotated(r):
                return law.pulse(row["port"], r * (1 - 2 * m) * np.pi / 6) @ initial

            # Readiness, the retained link and the meter on the displaced
            # single change this incoming upper ray only by a scalar.
            tetrahedron.check(abs(np.vdot(rotated(q), sim.hands[holder])), 1)
            if response != q:
                # Alter only the travelling sign's turn on this odd approval.
                sim.hands[holder] = rotated(response)
    op = event(sim, (0, 1), setting)
    joint = np.zeros((2, 2))
    phases = np.zeros((5, 5))
    state = np.kron(*sim.hands[:2])
    branches = pair_branches(sim, op)[0]
    assert len(branches) == 228
    for key, k in branches.items():
        if key[:2] == (0, 0):
            weight = np.linalg.norm(k @ state) ** 2
            joint[int(key[-1] == 4), int(key[-2] == 4)] += weight
            phases[key[-2], key[-1]] += weight
    tetrahedron.check(joint.sum(), np.exp((law.GAMMA - 8) / 8))
    joint /= joint.sum()
    row, answers = sim.compare(op, Branch((0, 0)))
    assert row["outcome"] == "strict" and np.all(sim.load == 1)
    tetrahedron.check(joint.sum(axis=1)[1], answers[-1]["probabilities"][4])
    tetrahedron.check(joint.sum(axis=0)[1], answers[-2]["probabilities"][4])
    assert max(abs(sim.cycles.T @ sim.electric)) <= 2
    sim.check()
    if follow:
        return sim, phases / phases.sum()
    return joint.ravel()


def verify():
    if not __debug__:
        raise RuntimeError("Enable assertions")
    cal = registration.frame()
    types = conjugates.dictionary(cal)
    words = [path(i) for i in (0, 1)]
    for word in words:
        assert [types[a, b] for a, b, _ in word] == [2] + [1] * 6 + [2] * 2 + [1]
    joint, _ = conjugates.models((words, (0, 1)), types, cal)
    for s in (-1, 1):
        for i, j in ((0, 1), (1, 0), (0, 0), (1, 1)):
            readings = (1 - 2 * i, 1 - 2 * j)
            predictions = np.mean([replay(s, readings, t) for t in range(2)], axis=0)
            tetrahedron.check(predictions, joint[i, j])
    # The marginal of each detector alone is identical for balanced
    # opposite and balanced common assignments.
    opposite = (joint[0, 1] + joint[1, 0]).reshape(2, 2) / 2
    common = (joint[0, 0] + joint[1, 1]).reshape(2, 2) / 2
    for axis in (0, 1):
        tetrahedron.check(opposite.sum(axis=axis), common.sum(axis=axis))
    d = joint[:, :, 1] + joint[:, :, 2]
    tetrahedron.check(d[0, 1], d[1, 0])
    a, b, c = d[0, 0], d[1, 1], d[0, 1]
    r = (c - b) / (2 * c - a - b)
    assert 0 < r < 1 and c > max(a, b)
    independent = r * r * a + (1 - r) ** 2 * b + 2 * r * (1 - r) * c
    lower = 1 - 0.01 / (c - max(a, b))
    return dict(
        opposite=opposite.tolist(),
        common=common.tolist(),
        different=d.tolist(),
        independent_upper=float(independent),
        maximizer=float(r),
        minimum_opposite_at_one_percent=float(lower),
    )


if __name__ == "__main__":
    print(json.dumps(verify(), indent=2))
