"""Direction of a three-leaf tour from successive local colour flags."""

from itertools import permutations
import json
from math import hypot, sin
from pathlib import Path

import numpy as np
from scipy.linalg import expm

from ...dynamics import PHASE_DENOMINATOR, RATE, Sector
from ..rest_reference import step

HUB = 2678
OUT = Path(__file__).with_suffix(".json")


def register():
    reg = step.wire(False)
    with np.load(step.s.RUNS / "level4-seed2026120113.npz") as a:
        raw = a["primary_rows"]
        ports, _ = step.s.native_inputs(a["neighbors"], a["reverse"], raw)
        ranks = np.ascontiguousarray(raw[:, 8:14]).view("<u2")
    visits = sorted((int(ranks[HUB, t]), int(x)) for t, x in ports[HUB])
    assert len(visits) == len({k for k, _ in visits}) == 3
    for k, x in visits:
        assert [int(ranks[x, t]) for t, y in ports[x] if y == HUB] == [k]
    return reg, visits


def sector(leaves, start):
    labels = dict.fromkeys(leaves, 1)
    labels[HUB] = 5
    labels[start] = 3
    model = Sector([(HUB, i) for i in leaves], labels, [-1] * 3)
    assert not any(model.exterior) and model.layers == ((0,), (1,), (2,))
    return model


def tour(leaves, order):
    """Post-contact flags on the active leaf, with all missed branches counted."""
    a, b, c = order
    s = sector(leaves, a)
    gates = [expm(-1j * s._generator(g)) for g in s.layers]
    v = s.launch()
    # Additional control resolves the entire word after every gate.
    resolved = abs(v) ** 2
    target = [a, HUB, b, HUB, c, HUB, a]
    ticks, flags = [], []
    for t in range(1, 16):
        k = (t - 1) % 3
        leaf = leaves[k]
        if leaf in target[:2]:
            ticks.append(t)
            target.pop(0)
        yes = target[0] == leaf
        flags.append(int(yes))
        mask = (np.array(s.words)[:, s.owners.index(leaf)] == 3) == yes
        v = mask * (gates[k] @ v)
        resolved = mask * (abs(gates[k]) ** 2 @ resolved)
        if len(target) == 1:
            break
    assert target == [a]
    return dict(
        order="".join("ABC"[leaves.index(x)] for x in (*order, a)),
        moves=ticks,
        flags=flags,
        elapsed=ticks[-1] - ticks[0],
        chance=float(np.vdot(v, v).real),
        resolved=float(sum(resolved)),
    )


def report():
    reg, visits = register()
    leaves = [x for _, x in visits]
    model = sector(leaves, leaves[0])
    cost = np.sum(np.square(model.fluxes), axis=1)
    increases = cost[model.swaps[:, 0]] - cost[0]
    omega = hypot(RATE, 4 / PHASE_DENOMINATOR)
    minimum = (RATE * sin(omega) / omega) ** 2
    return dict(
        release=reg["release"],
        level=reg["level"],
        seed=reg["seed"],
        manifest=reg["manifest_sha256"],
        archive=reg["archive_sha256"],
        scope="Isolated star, local leaf flags after each turn, elapsed from first contact",
        hub=HUB,
        priority_and_leaf=visits,
        price_numerator=sorted(set(cost.tolist())),
        increases=increases.tolist(),
        minimum_hop=minimum,
        tours=[tour(leaves, o) for o in permutations(leaves)],
    )


if __name__ == "__main__":
    print(json.dumps(report(), indent=2, allow_nan=False))
