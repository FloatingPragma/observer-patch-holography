"""Can an ignored question at home 0 change the reading two transfers later?"""

from functools import cache
from itertools import pairwise
import json
from math import prod
from pathlib import Path

from flint import acb_mat, arb, ctx
import numpy as np

from ... import candidate as law
from ...quantum.instrument import Branch, event
from . import bounds, generate, memory

ROUTE = (6, 0, 1, 2)
FACES = (4, 11, 5)
PORTS = (0, 1, 0)
PAIRS = ((0, 0), (1, 0), (2, 0), (0, 1), (1, 1), (0, 2))


def offers(sim, sign):
    ops, actors, _, _ = generate.table()
    denominators = []
    settings = []
    for k, (a, b) in enumerate(pairwise(ROUTE)):
        pending = ROUTE[k:]
        denominators.append(int(np.isin(actors, pending).any(axis=1).sum()))
        assert set(sim.face_homes[FACES[k]]).intersection(pending) == {a}
        slot = int(a > b)
        op = event(sim, sorted((a, b)), int(sign * (2 * slot - 1) > 0))
        assert sim.mesh.port[op.index] == PORTS[k]
        assert (2 * op.choice - 1) * (1 - 2 * slot) == -sign
        assert ops.count(op) == 13
        assert sum(o.kind == "face" and o.index == FACES[k] for o in ops) == 25
        settings.append(op)
    assert denominators == [420, 335, 250]
    return settings, denominators


def native(graph, sign, ops, words):
    """One positive discarded branch. Sum over the carrier's thermal preparation."""
    loads = np.ones(20, int)
    loads[6] += sign
    loads[13] -= sign
    weights = np.exp(-law.BETA * np.array([0, 1, 1]))
    answer = 0.0
    for level, weight in enumerate(weights / weights.sum()):
        sim = law.ExponentialRepair(loads, *graph)
        sim.reserve2.fill(6)
        sim.reserve2[list(ROUTE)] = [9, 7, 7, 7]
        sim.energy2 = sim.total()
        sim.hands[:] = np.eye(5)[4]
        sim.hands[6] = np.eye(5)[level]
        for k, op in enumerate(ops):
            home = ROUTE[k]
            face = FACES[k]
            index = sim.face_homes[face].index(home)
            assert sim.reserve2[home] == 9 - k
            for letter in words[k]:
                reply = [0] * 5
                reply[index] = int(letter == "W")
                rec, ans = sim.compare(law.Opportunity("face", face, 0), Branch(reply))
                assert rec["outcome"] in ("stable", "waiting")
                weight *= ans[index]["probabilities"][reply[index]]
            rec, ans = sim.compare(op, Branch([0, 0]))
            assert rec["outcome"] == "odd" and rec["before"]["electric"] == [0]
            assert sim.load[ROUTE[k + 1]] == 1 + sign and sim.load[home] == 1
            assert max(abs(sim.cycles.T @ sim.electric)) <= 2
            assert all(r["home"] == home for r in ans[2:])
            weight *= prod(r["probabilities"][0] for r in ans[:2])
        assert np.all(sim.reserve2 == 6)
        # The detector is read before its next action, for any question.
        _, ans = sim.compare(law.Opportunity("face", 0, 0), Branch([0] * 5))
        assert ans[2]["home"] == 2
        answer += weight * ans[2]["probabilities"][0]
    return answer


def responses(sign, control=None):
    """Ball arithmetic on the travelling lower sector. Keep the full success weight."""
    _, _, turns, proj = bounds.geometric()
    a = (-arb(1) / 16).exp()
    rho = (proj[0] + proj[1] * a) * (1 / (1 + 2 * a))
    initial = acb_mat([[rho[k // 3, k % 3]] for k in range(9)])
    peer = ((arb(5).sqrt() - 4) / 32).exp()
    rotations = [bounds.channel(turns[p][(1 - sign) // 2]) for p in PORTS]
    erase = bounds.channel(proj[0]) + bounds.channel(proj[1])
    meters = []
    for extra in (3, 2, 1, 0):
        r, total = bounds.filters(proj, extra)
        # In the geometric basis both score projectors are real.
        active = r.conjugate() if extra == 1 and control == "reverse" else r
        meters.append(dict(R=active, W=total - r))

    @cache
    def response(pre, x, y):
        v = initial
        for k, word in enumerate((pre, x, y)):
            v = rotations[k] * memory.after(word + "R", v, meters[k]) * peer
            if k == 1 and control == "erase":
                v = erase * v
        v = meters[3]["R"] * v
        return memory.value(v[0, 0] + v[4, 0] + v[8, 0])

    return response


def contrast(f, pre, x="", y=""):
    return f(pre, x + "R", y) + f(pre, x + "W", y) - f(pre, x, y)


def calibration():
    tick = json.loads(Path(__file__).with_name("one_tick.json").read_text())
    price = json.loads(Path(__file__).with_name("spending.json").read_text())["visits"][
        "5"
    ]
    scale = arb(price["paid"], "1e-20") / arb(price["blocked"], "1e-20")
    p, q, angle = [arb(tick[k], "1e-14") for k in ("low", "high", "angle")]
    return scale, p / scale, q / scale, angle


def panel(sign, graph):
    ops, denoms = offers(law.LocalRepair(np.ones(20, int), *graph), sign)
    f = responses(sign)
    erase = responses(sign, "erase")
    reverse = responses(sign, "reverse")
    observed = {}
    trials = set()
    for i, j in PAIRS:
        x, y = "R" * i, "R" * j
        g = contrast(f, "R", x, y)
        observed[i, j] = g
        assert abs(g) > arb("3e-7")
        assert abs(g + contrast(f, "W", x, y)) < arb("1e-30")
        assert abs(contrast(f, "", x, y)) < arb("1e-30")
        assert abs(contrast(erase, "R", x, y)) < arb("1e-30")
        for pre in ("", "R", "W"):
            trials.update((pre, word, y) for word in (x, x + "R", x + "W"))
    trials.update(("R", x, "W") for x in ("", "R", "W"))
    readings = []
    for words in sorted(trials):
        value = f(*words)
        exposure = prod(
            13 / n * (25 / n) ** len(word)
            for n, word in zip(denoms, words, strict=True)
        )
        assert abs(native(graph, sign, ops, words) - float(value)) < 2e-13
        readings.append([*words, float(value), exposure * float(value)])

    # Supply only the first two contrasts and independent stationary calibrations.
    scale, p, q, angle = calibration()
    g0, g1 = [arb(memory.decimal(observed[i, 0], 18), "1e-18") for i in (0, 1)]
    g2 = 2 * (p * q).sqrt() * angle.cos() * g1 - p * q * g0
    held = []
    for i, j in PAIRS[2:]:
        predicted = (g1 if i + j == 1 else g2) * scale**j
        assert abs(predicted - observed[i, j]) < arb("1e-17")
        held.append([i, j, float(predicted), float(observed[i, j])])
    mixed = contrast(f, "R", "", "R") + contrast(f, "R", "", "W") - observed[0, 0]
    wait = ((1 - scale * p) * (1 - scale * q)).sqrt()
    forecast = scale * g1 + (wait - 1) * g0
    assert abs(forecast - mixed) < arb("1e-17")
    assert abs(mixed) > arb("7e-8")
    assert abs(contrast(erase, "R", "", "W")) < arb("1e-30")
    reverse_error = contrast(reverse, "R", "", "R") - scale * contrast(
        reverse, "R", "R", ""
    )
    assert abs(reverse_error) > arb("1e-8")
    return dict(
        first=[float(g0), float(g1)],
        held=held,
        mixed_forecast=float(forecast),
        mixed=float(mixed),
        reversed_error=float(reverse_error),
        readings=readings,
    )


def verify():
    if not __debug__:
        raise RuntimeError("Enable assertions")
    graph = law.graph()
    with ctx.workprec(160):
        return {str(s): panel(s, graph) for s in (1, -1)}


if __name__ == "__main__":
    print(json.dumps(verify(), indent=2))
