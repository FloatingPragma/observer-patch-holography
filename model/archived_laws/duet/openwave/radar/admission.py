"""Change the return detector after departure without spending at either end."""

from copy import deepcopy
from itertools import product
import json
from math import exp, pi, prod

import numpy as np

from ... import candidate as law
from ...quantum.instrument import Branch, event
from ...receipts import same
from ..pair_energy import BOTH, compare
from ..recoil import BASIS, PEERS, SETTING, STAR, read_tick
from ..release import touch

# Match the same native analyser output even if a solver swaps the two
# equal-score columns. The z axis is a separate 1-by-1 block of the score.
TAG = int(np.argmax(abs(law.FRAME[2])))


def prepare(graph, sign, partner, last):
    loads = np.ones(20, int)
    loads[0] += sign
    sim = law.ExponentialRepair(loads, *graph)
    sim.reserve2.fill(6)
    sim.reserve2[[0, 6, 15, 16]] = [8, 8, 7, 7]
    sim.energy2 = sim.total()
    sim.hands[:] = BASIS[4]
    sim.hands[6] = BASIS[TAG]
    row, weight = compare(sim, "load", 0, 6, int(sign < 0), (*BOTH, 1, TAG))
    assert row["after"] == dict(load=[1, 1 + sign], reserve2=[7, 7], electric=[-sign])
    for bit in (1, last):
        row, p = compare(sim, "load", 0, partner, bit, BOTH)
        assert row["outcome"] == "quiet" and row["before"] == row["after"]
        weight *= p
    return sim, weight


def prediction(partner, last):
    """From the receiving tag, two known turns and one intervening filter."""
    port = {1: 1, 4: 5}[partner]
    score = np.array([0, 1, 1])
    ready = np.exp((score - 3.5) / 16)
    u = law.pulse(port, pi / 6)[:3, :3]
    v = u[:, TAG] * np.sqrt(ready) * np.exp(-1j * score / 16)
    out = (u if last else u.conj().T) @ (v / np.linalg.norm(v))
    return float(abs(out) ** 2 @ ready)


def arm(graph, sign, partner, last):
    sim, weight = prepare(graph, sign, partner, last)
    q = exp((law.GAMMA - 3.5) / 16)
    p = prediction(partner, last)
    # Direct 0-6 test. Keep all 0 replies on a tick of 6. In a separate
    # comparison require 6 to wait here and integrate the filtered rays at 0.
    direct = dict(refund=0.0, hold=0.0, wait=0.0)
    moved = np.zeros(3)
    bridge = 0.0
    for bit, a, b in product(range(2), repeat=3):
        trial = deepcopy(sim)
        row, reports = trial.compare(event(sim, (0, 6), bit), Branch([a, b]))
        pair = reports[0]["probabilities"][a] * reports[1]["probabilities"][b] / 2
        if b:
            assert row["outcome"] == "waiting"
            bridge += pair
            moved += pair * read_tick(trial)[0]
        elif a:
            assert row["outcome"] == "waiting"
            direct["wait"] += pair / q
        else:
            assert row["outcome"] == "odd"
            refund = row["before"] != row["after"]
            if refund:
                assert row["after"] == dict(
                    load=[1 + sign, 1], reserve2=[8, 8], electric=[0]
                )
            direct["refund" if refund else "hold"] += pair / q
    assert same(list(direct.values()), [p / 2, p / 2, 1 - p])
    assert abs(bridge - (1 - q)) < 1e-12
    moved /= bridge
    assert same(moved.tolist(), [13 / 165 * r for r in (p, q, q)])

    def prefix(sites):
        return weight * float(SETTING / touch(sim, sites | {partner})) ** 3

    def either(sites):
        return float(2 * SETTING / touch(sim, sites))

    alpha = float(touch(sim, {6}) / touch(sim, STAR))
    markers = prod(either({6, *PEERS[i:]}) for i in range(3))
    tick = alpha * q / (1 - alpha * (1 - q))
    return dict(
        ready_0=p,
        direct=direct,
        move_or_hold_each_0_15_16=moved.tolist(),
        expected_seam_cost=float(moved[1] + moved[2] - moved[0]),
        free_direct=prefix({0, 6}) * either({0, 6}) * q,
        free_matched=prefix(STAR) * either(STAR) * bridge * tick * markers,
    )


def verify():
    if not __debug__:
        raise RuntimeError("Enable assertions")
    assert TAG in (1, 2) and abs(law.FRAME[2, TAG]) > 1 - 1e-12
    graph = law.graph()
    report = {}
    for partner in (4, 1):
        arms = {}
        for last, name in enumerate(("reverse", "repeat")):
            arms[name] = arm(graph, 1, partner, last)
            assert same(arms[name], arm(graph, -1, partner, last))
        a, b = arms.values()
        for key in ("free_direct", "free_matched"):
            assert a[key] > 0 and abs(a[key] / b[key] - 1) < 1e-12
        contrast = b["expected_seam_cost"] - a["expected_seam_cost"]
        if partner == 4:
            assert 0.00057 < contrast < 0.00058
        else:
            assert same(a, b)
        report[str(partner)] = dict(arms=arms, repeat_minus_reverse_cost=contrast)
    return report


if __name__ == "__main__":
    print(json.dumps(verify(), indent=2))
