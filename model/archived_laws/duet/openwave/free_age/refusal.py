"""A second turn after refusals at the same port. Native branches only."""

from copy import deepcopy
from math import cos, exp, log10, sin, sqrt
from pathlib import Path
import json
import numpy as np

from model.candidate_laws.duet import candidate as law

HERE = Path(__file__).resolve().parent

CASES = (
    (1, 1),
    (2, 1),
    (2, 2),
    (3, 1),
    (3, 2),
    (3, 3),
    (6, 1),
    (6, 3),
    (6, 5),
    (12, 1),
    (12, 7),
    (12, 12),
    (25, 13),
)


def answer(engine, pair, bit, labels, result):
    index = engine.mesh.pair.tolist().index(pair)
    op = law.Opportunity("load", index, bit)
    assert engine.mesh.port[index] == (1 if pair == [0, 1] else 5)
    row, replies = engine.compare(op, recorded_choices=[{"answer": a} for a in labels])
    assert row["outcome"] == result
    chance = 13 / 1200
    assert [r["answer"] for r in replies] == labels
    for r in replies:
        options = {
            "readiness": ("ready", "wait"),
            "work": (0, 1, 3),
            "phase": (0, 1, 2, 3, 4),
        }
        chance *= r["probabilities"][options[r["kind"]].index(r["answer"])]
    assert chance > 0
    return chance, replies


def branch(graph, travel, pattern):
    loading = np.ones(20, int)
    loading[0], loading[1] = 2, 0
    engine = law.ExponentialRepair(loading, *graph)
    engine.hands[:] = np.eye(5)[4]
    engine.hands[0] = np.eye(5)[0]
    engine.reserve2[:] = 6
    engine.reserve2[[0, 4, 6]] = 7
    engine.energy2 = engine.total()
    approved = ["ready", "ready"] + ([3, 4] if travel else [])
    first, _ = answer(engine, [0, 4], int(not travel), approved, "odd")
    holder = 4 if travel else 0
    assert engine.load[holder] == 2
    Q = engine.reserve2[holder] / 2
    assert Q == (3 if travel else 3.5)
    before = engine.snapshot(
        law.Opportunity("load", engine.mesh.pair.tolist().index([0, 4]), 1)
    )
    prefix = log10(first)
    for ready in pattern:
        # All intervening offers are refused. The partner always waits.
        labels = ["wait", "wait"]
        labels[int(travel)] = "ready" if ready else "wait"
        chance, _ = answer(engine, [0, 4], 1, labels, "waiting")
        prefix += log10(chance)
        after = engine.snapshot(
            law.Opportunity("load", engine.mesh.pair.tolist().index([0, 4]), 1)
        )
        assert before == after
    second, _ = answer(engine, [0, 4], 1, approved, "odd")
    prefix += log10(second)
    assert not engine.electric.any() and np.array_equal(engine.load, loading)
    assert engine.reserve2.tolist() == [6 + int(i in (0, 4, 6)) for i in range(20)]
    # Branch over the actual native receiver work choices. Keep the
    # opposite endpoint's product output fixed and pool ground tags.
    mass = 0.0
    source = None
    ground = 0.0
    for w in (0, 1, 3):
        run = deepcopy(engine)
        for tag in (0, 3):
            final = deepcopy(run)
            p, replies = answer(
                final, [0, 1], 0, ["ready", "ready", 3, w, 4, tag], "strict"
            )
            assert replies[-1]["home"] == 1 and replies[-1]["kind"] == "phase"
            if source is None:
                source = replies[0]["probabilities"][0]
            assert source == replies[0]["probabilities"][0]
            assert np.all(final.load == 1)
            assert max(abs(final.cycles.T @ final.electric)) <= 2
            ground += p
            # Divide each joint branch by both conditional probabilities
            # to recover the total terminal mass at the fixed partner answer.
            if w == 0 and tag == 0:
                mass = p / (
                    replies[3]["probabilities"][0] * replies[5]["probabilities"][0]
                )
    assert 0 < ground < mass
    return ground / mass, source, prefix + log10(ground)


def decode(n, k, travel, p, ready):
    # Divide out the attenuation from rejected events and the final approval.
    q = 3 if travel else 3.5
    eta = sqrt((1 - exp(-(q - 1) / 16)) / (1 - exp(-q / 16)))
    z = exp(-k / 32) / eta ** (n - k)
    d = exp(-1 / 16)
    before = p / (d + (1 - d) * p)
    independent = (1 - ready / exp(-2.5 / 16)) / (1 - d)
    assert abs(before - independent) < 1e-12
    lam = complex(sqrt(3) / 2, (-1 if travel else 1) / 2)
    c = (3 + 2 * lam) / 5
    b = 6 * (lam - 1) ** 2 / 25
    A = c * c
    norm = abs(c) ** 2 * z * z + 1 - abs(c) ** 2
    baseline = abs(A) ** 2 * z * z + abs(b) ** 2
    coef = 2 * A.conjugate() * b
    assert abs(coef.real) > 0.11 and abs(coef.imag) > 0.012
    return coef, (norm * before - baseline) / z, (norm * independent - baseline) / z


def check():
    graph = law.graph()
    table = []
    for n, k in CASES:
        assert 0 < k <= n
        mask = [False] * (n - k) + [True] * (k - 1)
        readings = []
        entries = []
        for travel in (False, True):
            g, r, weight = branch(graph, travel, mask)
            if mask != mask[::-1]:
                alt = branch(graph, travel, mask[::-1])
                assert (
                    max(abs(x - y) for x, y in zip((g, r, weight), alt, strict=True))
                    < 1e-10
                )
            readings.append(decode(n, k, travel, g, r))
            entries.append(
                dict(
                    ground=round(g, 12),
                    ready_at_0=round(r, 12),
                    log10_ground_branch=round(weight, 7),
                )
            )
        h, t = readings
        assert h[0] == t[0].conjugate()
        for i in (1, 2):
            C = (h[i] + t[i]) / (2 * h[0].real)
            S = (h[i] - t[i]) / (2 * h[0].imag)
            assert abs(C - cos(k / 16)) < 1e-10 and abs(S - sin(k / 16)) < 1e-10
        table.append(
            dict(
                attempts=n,
                ready=k,
                holds=entries[0],
                trip=entries[1],
                quadratures=[round(C, 9), round(S, 9)],
            )
        )
    assert table[0]["quadratures"] == table[1]["quadratures"] != table[2]["quadratures"]
    return dict(cases=table)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions required")
    result = check()
    receipt = HERE / "refusal.json"
    if receipt.exists():
        assert json.loads(receipt.read_text()) == result
    print(json.dumps(result, indent=2))
