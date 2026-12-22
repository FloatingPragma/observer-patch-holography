"""Sharp single-run discrimination bounds on all passive records after strict."""

from copy import deepcopy
from itertools import product
import json

from flint import arb, ctx
import numpy as np

from ... import candidate as law
from ...quantum.instrument import Branch, event
from ..frames import survey
from . import after_pair, conjugate_check, joint_sign, tetrahedron

DETOUR = [(0, 4), (2, 3)]
SIGN = (1, -1)
SLOTS = (1, 5, 0)  # indices in conjugate_check.pulses


def slot(h, j):
    mesh = survey.GRAPH[0]
    return SLOTS.index(int(mesh.port[mesh.pair.tolist().index(sorted((h, j)))]))


def detour(sign, common, setting, first_input=None):
    """Native two moves, strict and every payee of the one enabled face."""
    load = np.ones(20, int)
    load[0] += sign
    load[2] -= sign
    sim = law.ExponentialRepair(load, *survey.GRAPH)
    sim.reserve2[:] = 6
    sim.reserve2[[0, 2, 3, 4]] = 7
    sim.hands[:] = np.eye(5)[4]
    sim.energy2 = sim.total()
    for k, (h, j) in enumerate(DETOUR):
        q = sign * (1 - 2 * k)
        first = sign if first_input is None else first_input
        response = first if common or k == 0 else -first
        angle = -q * np.pi / 6
        port = SLOTS[slot(h, j)]
        target = np.eye(5)[4 if response == 1 else 3]
        if first_input is not None:
            sim.hands[h] = law.pulse(port, -angle) @ target
        op = event(sim, (h, j), int(q < 0))
        row, answers = sim.compare(op, Branch((0, 0)))
        assert row["outcome"] == "odd" and answers[-1]["answer"] == 4
        tetrahedron.check(
            answers[-1]["probabilities"][4], abs(law.pulse(port, -angle)[4, 4]) ** 2
        )
        if first_input is None:
            target = law.pulse(port, -response * np.pi / 6)[:, 4]
            if q != response:
                # As in joint_sign, change only the travelling odd turn.
                sim.hands[j] = target
        tetrahedron.check(abs(np.vdot(target, sim.hands[j])), 1)
    # The first traveller is at 4, the higher endpoint. Its tag goes to 3.
    row, answers = sim.compare(event(sim, (3, 4), 1 - setting), Branch((0, 0)))
    assert row["outcome"] == "strict" and np.all(sim.load == 1)
    contrast = abs(sim.cycles.T @ sim.electric)
    assert contrast[0] == 3 and max(contrast[1:]) <= 2
    assert sim.reserve2.sum() == 122 and sim.electric @ sim.electric == 3
    for k in range(5):
        child = deepcopy(sim)
        row, _ = child.compare(law.Opportunity("face", 0, k), Branch((0,) * 5))
        assert row["outcome"] == "released"
        assert child.reserve2.sum() == 124 and child.electric @ child.electric == 2
        assert max(abs(child.cycles.T @ child.electric)) <= 2
    return [a["probabilities"][4] for a in answers[-2:]]


def check_native(name, p):
    """Compare the interval calculation with all response/strict settings."""
    for i, common, t in product(range(2), repeat=3):
        j = i if common else 1 - i
        if name == "joint":
            sim, phases = joint_sign.replay(
                SIGN[i], (SIGN[i], SIGN[j]), 1 - t, follow=True
            )
            index = sim.mesh.pair.tolist().index([0, 1])
            assert sim.electric[index] == -SIGN[i]
            # First traveller goes to home 1, second to home 0.
            readings = [phases[:, 4].sum(), phases[4, :].sum()]
            tetrahedron.check(
                phases, np.outer(phases.sum(axis=1), phases.sum(axis=0))
            )
        elif name == "prepared":
            readings = detour(1, common, 1 - t, SIGN[i])
            tetrahedron.check(readings, detour(-1, common, 1 - t, SIGN[i]))
        else:
            readings = detour(SIGN[i], common, 1 - t)
        tetrahedron.check(readings, [float(p[0, i, t]), float(p[1, j, t])])


def experiment(name):
    """Inputs to the two local tag readers before suppression of the setting."""
    if name == "joint":
        words = [joint_sign.path(i) for i in range(2)]
        end = (0, 1)
    else:
        words = [[(h, j, 1)] for h, j in DETOUR]
        end = (4, 3)
    turns = conjugate_check.pulses()
    types = {(h, j): slot(h, j) for word in words for h, j, _ in word}
    p = np.empty((2, 2, 2), dtype=object)
    upper = arb(1)
    for k, word in enumerate(words):
        h, j, _ = word[0]
        gate = turns[types[h, j], 1]
        upper *= abs(gate[1, 1]) ** 2
        for i, s in enumerate(SIGN):
            a = conjugate_check.rates(word, slot(*end), types, turns, s)
            if name == "prepared":
                a = [(2 + s * arb(3).sqrt()) / 4] * 2
            # One fair terminal setting, opposite senses on the two hands.
            p[k, i] = a[::-1] if k else a
    check_native(name, p)
    return p, float(upper)


def tv(delta):
    return sum(abs(x) for x in delta.flat) / 2


def bounds(name):
    p, keep = experiment(name)
    # Difference of opposite and common laws at each opening and setting.
    delta = np.empty((2, 2, 2, 2), dtype=object)
    for i, t in product(range(2), repeat=2):
        a = (1 + p[0, i, t]) / 2
        b = (p[1, 1 - i, t] - p[1, i, t]) / 2
        delta[i, t] = np.outer([1 - a, a], [-b, b])
    per_sign = delta.sum(axis=1) / 2
    balanced = per_sign.sum(axis=0) / 2
    hidden = tv(balanced)
    signed = tv(per_sign) / 2
    revealed = tv(delta) / 4
    for x in (hidden, signed, revealed):
        assert x.rad() < arb("1e-35") and 0 < x < 1
    # The positive cells give the optimum decision using only clock calls.
    disagreement = np.array([[False, True], [True, False]])
    for i in range(2):
        if name == "detour":
            expected = ~disagreement
        else:
            expected = np.tile([i == 0, i == 1], (2, 1))
        assert np.array_equal(per_sign[i] > 0, expected)
    expected = ~disagreement if name == "detour" else disagreement
    assert np.array_equal(balanced > 0, expected)
    if name == "detour":
        assert abs(hidden - arb(1) / 320) < arb("1e-35")
        assert abs(signed - hidden) < arb("1e-35")
        assert abs(revealed - 1 / arb(320).sqrt()) < arb("1e-35")
    elif name == "prepared":
        assert abs(hidden - arb(3) / 16) < arb("1e-35")
        assert abs(signed - arb(3).sqrt() / 4) < arb("1e-35")
    else:
        assert abs(revealed - signed) < arb("1e-35")
    return dict(
        upper_control_probability=keep,
        blind_tv=float(hidden),
        blind_success=float((1 + hidden) / 2),
        # Prepared inputs are independent of the trail. There the extra
        # signed information below is the first input label itself.
        trail_tv=float(hidden if name == "prepared" else signed),
        signed_tv=float(signed),
        signed_success=float((1 + signed) / 2),
        signed_and_setting_tv=float(revealed),
    )


def verify():
    if not __debug__:
        raise RuntimeError("Enable assertions")
    _, error = after_pair.stopped_bound()
    with ctx.workprec(160):
        result = {name: bounds(name) for name in ("joint", "detour", "prepared")}
    return dict(ticks=after_pair.TICKS, success_loss=2 * error, **result)


if __name__ == "__main__":
    print(json.dumps(verify(), indent=2))
