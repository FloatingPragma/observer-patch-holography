"""Native sharp-map identity and a phase-sensitive two-transfer control."""

import json
from itertools import product
from math import exp, pi, sqrt
from pathlib import Path
import numpy as np

from ... import candidate as law
from ...receipts import same

EYE = np.eye(5, dtype=complex)
U = law.DOUBLET


def near(x, y):
    np.testing.assert_allclose(x, y, rtol=0, atol=2e-12)


def diagonal_blocks(x):
    return U @ x @ U + (EYE - U) @ x @ (EYE - U)


def branches():
    # Exact binary arithmetic on 2 times the projectors and their channels.
    # Values throughout are small Gaussian integers.
    count = 0
    for h, phase in enumerate((1, 1j)):

        def projector(s, phase=phase):
            v = EYE[0] + s * phase * EYE[3]
            return np.outer(v, v.conj())

        plus, minus = projector(1), projector(-1)
        near(plus, 2 * np.outer(law.basis(h)[:, 0], law.basis(h)[:, 0].conj()))
        near(minus, 2 * np.outer(law.basis(h)[:, 3], law.basis(h)[:, 3].conj()))
        for j in (1, 2, 4):
            assert np.array_equal(law.basis(h)[:, j], EYE[j])
        for i, j in product(range(5), repeat=2):
            x = np.outer(EYE[i], EYE[j])
            combined = plus @ x @ plus + minus @ x @ minus
            z = diagonal_blocks(x)
            target = (x[0, 0] + x[3, 3]) * (plus + minus)
            assert np.array_equal(diagonal_blocks(combined), target)
            assert np.array_equal(plus @ z @ plus + minus @ z @ minus, target)
            count += 1
        # Keeping the phase sign discriminates identical diagonal blocks.
        assert np.array_equal(diagonal_blocks(plus), diagonal_blocks(minus))
        assert np.trace(plus @ plus) == 4 and np.trace(plus @ minus) == 0
    for port, sign in product(range(12), (-1, 1)):
        turn = law.pulse(port, sign * pi / 6)
        near(turn, diagonal_blocks(turn))
    both = np.kron(U, U)
    near(law.STRICT_SIGN, np.eye(25) - 2 * both)
    return count


def control():
    graph = law.graph()
    mesh = graph[0]
    assert mesh.pair[[0, 2]].tolist() == [[1, 2], [2, 3]]
    assert mesh.port[0] == 0 and law.BETA == 1 / 16 and law.INITIAL2 == 38
    beta = law.BETA
    u = EYE[0]
    p = law.FRAME.conj().T @ law.ports.P[0] @ law.FRAME
    near(p[0, 0], 2 / 5)
    v = (p @ u - 2 * u / 5) * 5 / sqrt(6)
    near(np.linalg.norm(v), 1)
    near(v[[0, 3, 4]], 0)
    result = {}
    for s in (1, -1):
        total = 0.0
        observations = []
        for work, phase in product(law.LEVELS, (0, 1, 2, 3)):
            loads = np.ones(20, dtype=int)
            loads[1] = 2
            sim = law.ExponentialRepair(loads, *graph)
            sim.hands[:] = u
            sim.hands[1] = (u + s * 1j * np.exp(1j * beta) * v) / sqrt(2)

            def move(index, label, ray):
                rec, log = sim.compare(
                    law.Opportunity("load", index, 0),
                    recorded_choices=[
                        dict(answer=x) for x in ("ready", "ready", label, ray)
                    ],
                )
                assert rec["outcome"] == "odd"
                assert rec["after"]["load"] == [1, 2]
                return log, float(
                    log[0]["probabilities"][0] * log[1]["probabilities"][0]
                )

            first, approval = move(0, work, phase)
            near(approval, exp(-38 * beta) * (1 + exp(beta)) / 2)
            assert sim.reserve2[2] == 37
            total += (
                first[2]["probabilities"][law.LEVELS.index(work)]
                * first[3]["probabilities"][phase]
            )
            weight = abs(sim.hands[2, 0]) ** 2
            second, moved = move(2, 0, 0)
            ready = second[0]["probabilities"][0]
            near(ready, exp(-18.5 * beta) * (weight + (1 - weight) * exp(beta)))
            near(moved, ready * exp(-19 * beta))
            observations.append([approval, weight, ready, moved])
        near(total, 1)
        for row in observations:
            near(row, observations[0])
        result[str(s)] = dict(
            zip(("first", "zero", "ready", "transfer"), map(float, observations[0]))
        )
    diff = {k: result["1"][k] - result["-1"][k] for k in result["1"]}
    delta = 2 * exp(beta / 2) * sqrt(6) / (5 * (1 + exp(beta)))
    near(diff["first"], 0)
    near(diff["zero"], delta)
    near(diff["ready"], -exp(-18.5 * beta) * (exp(beta) - 1) * delta)
    near(diff["transfer"], exp(-19 * beta) * diff["ready"])
    assert diff["transfer"] < -0.003
    return dict(arms=result, delta=diff)


def native(held):
    sim = law.ExponentialRepair([1, 2] + [1] * 18, *law.graph())
    probability = 1.0
    ticks = [0] * 4
    for idx, sequence in [
        (1, "RR" if held else "WR"),
        (1, "WW" if held else "RW"),
        (0, "RR"),
        (2, "RR"),
    ]:
        choices = ["ready" if x == "R" else "wait" for x in sequence]
        if idx != 1:
            choices.extend([3, 4])
        record, answers = sim.compare(
            law.Opportunity("load", idx, 0),
            recorded_choices=[dict(answer=x) for x in choices],
        )
        assert record["outcome"] == ("odd" if sequence == "RR" else "waiting")
        weight = 1.0
        for reply in answers[:2]:
            weight *= reply["probabilities"][int(reply["answer"] == "wait")]
            ticks[reply["home"]] += int(reply["answer"] == "ready")
        if idx != 1:
            assert record["after"]["load"] == [1, 2]
            assert answers[2]["probabilities"][2] * answers[3]["probabilities"][4] > 0
        if idx == 2:
            return dict(
                prefix=probability,
                ready=answers[0]["probabilities"][0],
                transfer=weight,
            )
        probability *= weight
        if idx == 0:
            assert ticks == [1, 2, 1, 0]
            assert sim.reserve2.tolist() == [38, 37, 37] + [38] * 17


def certify(held):
    from fractions import Fraction
    from model.candidate_laws.duet.openwave.current import frame
    from model.candidate_laws.duet.openwave.release import touch

    turns, source, _, _ = frame()
    iv = turns[1, 1][0, 0].ctx
    iv.dps = 45
    scores = [0, 1, 1, (3 + iv.sqrt(5)) / 2, (3 + iv.sqrt(5)) / 2]

    def ready(price):
        return np.diag(
            [iv.exp((iv.mpc(0, 1) - 0.5) * (price - g) / 16) for g in scores]
        )

    def norm(v):
        return sum(abs(x) ** 2 for x in v)

    r = ready(19)
    w = np.diag([iv.sqrt(1 - iv.exp((g - 19) / 16)) for g in scores])
    before = w @ r @ source
    if held:
        before = turns[1, 1] @ before
    moved = turns[0, -1] @ r @ before
    fresh = norm(r @ source)
    second = norm(ready(18.5) @ moved) / norm(moved)
    actual = native(held)
    for name, number in dict(
        prefix=norm(w @ r @ source) * norm(moved) * fresh,
        ready=second,
        transfer=fresh * second,
    ).items():
        assert number.delta < 1e-35
        near(actual[name], float(number.mid))
    sim = law.ExponentialRepair([1, 2] + [1] * 18, *law.graph())
    chance = Fraction(13, 1200) / touch(sim, {2, 3})
    assert chance == Fraction(13, 250)
    actual["free"] = float(chance) * actual["transfer"]
    local_word = chance
    for pending in ({0, 1, 2, 3}, {0, 1, 2, 3}, {1, 2, 3}):
        local_word *= Fraction(13, 1200) / touch(sim, pending)
    assert local_word == Fraction(28561, 14773500000)
    actual["free_opening"] = float(local_word) * actual["prefix"] * actual["transfer"]
    return actual, fresh * second


def collect():
    if not __debug__:
        raise RuntimeError("Use Python without -O")
    held, hp = certify(True)
    split, sp = certify(False)
    assert hp < sp and 0.00006906416 < sp - hp < 0.00006906417
    near(held["prefix"], split["prefix"])
    data = dict(
        sharp_units=branches(), control=control(), native=dict(held=held, split=split)
    )
    return data


def verify():
    out = collect()
    assert same(out, json.loads(Path(__file__).with_suffix(".json").read_text()))
    return out


if __name__ == "__main__":
    print(verify())
