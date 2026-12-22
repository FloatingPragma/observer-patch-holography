"""Short paths of the ordinary lottery. The reader receives only scalar chances."""

from itertools import pairwise
from flint import acb_mat, arb

from ..radar import bounds, memory
from .reader import SOURCE, arms
from ... import candidate as law


def vectorize(x):
    return acb_mat([[x[i // 3, i % 3]] for i in range(9)])


def local_maps():
    """Sum a whole stay up to the next payment on the actual source contacts."""
    sim = law.LocalRepair([1] * 20, *law.graph())
    eye, _, turns, proj = bounds.geometric()
    identity = bounds.channel(eye)
    a = (-arb(1) / 16).exp()
    start = vectorize((proj[0] + proj[1] * a) * (1 / (1 + 2 * a)))
    trace = acb_mat([[int(i % 4 == 0) for i in range(9)]])
    axes = {
        int(sum(pair) - SOURCE): int(p)
        for pair, p in zip(sim.mesh.pair, sim.mesh.port, strict=True)
        if SOURCE in pair
    }
    assert sorted(axes) == arms(SOURCE).tolist()
    d = ((arb(5).sqrt() - 3) / 32).exp()
    q = d * (-arb(1) / 32).exp()
    events = {}
    for h in range(sim.mesh.n):
        held = h == SOURCE
        ready, channel = bounds.filters(proj, int(held))
        stay = (identity - channel) * 165
        for k, axis in axes.items():
            for turn in turns[axis]:
                stay += (
                    (identity - bounds.channel(turn))
                    * ready
                    * (13 * (q if h == k else d))
                )
        costs = {}
        for pair in sim.mesh.pair:
            if h not in pair:
                continue
            j = int(sum(pair) - h)
            move = identity * (2 * d * q)
            if held:
                move = ready * (2 * d)
            elif j == SOURCE:
                move = ready * (2 * q)
            costs[int(j)] = move
            stay += move
        inverse = stay.inv()
        for j, move in costs.items():
            events[h, j] = move * inverse
        if held:
            # b's first own question must pay 18. Alternatively allow one
            # approved face at b on its preceding personal question.
            events["now"] = costs[18] * (arb(1) / 165)
            events["face"] = events["now"] * ready * (arb(75) / 165)
    return start, trace, events


def probabilities(places):
    s, t, m = local_maps()

    # Follow the full list of actual contacts. The inverse separately
    # exploits equal exit maps at some of these homes.
    def follow(sequence, gate=None):
        result = m[9, 2] ** 0
        for edge in pairwise(sequence):
            step = m[gate] if gate and edge == (13, 18) else m[edge]
            result = step * result
        return result

    base = follow([9, 18, 9])
    paths = dict(
        empty=base**0,
        base=base,
        two=follow([9, 2, 9]),
        five=follow([9, 2, 1, 5, 19, 9]),
        via14=follow([9, 19, 14, 19, 9]),
        via12=follow([9, 2, 3, 8, 17, 12, 17, 8, 3, 2, 9]),
    )
    for name in ("any", "now", "face"):
        paths[name] = follow([9, 18, 13, 18, 9], None if name == "any" else name)
    suffix = acb_mat([(t * base**i).entries() for i in range(9)])
    prefix = acb_mat([(base**j * s).entries() for j in range(9)]).transpose()
    result = {}
    for key, op in paths.items():
        table = suffix * op * prefix
        rows = []
        for i in range(9):
            row = []
            for j in range(9):
                prob = memory.value(table[i, j])
                assert prob > 0 and (
                    prob < 1 or (i == j == 0 and key == "empty" and prob.contains(1))
                )
                row.append(memory.decimal(prob, places))
            rows.append(row)
        result[key] = rows
    return result
