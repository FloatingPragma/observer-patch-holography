"""How much of a hand can native observers see across a persistent signed transfer?"""

from fractions import Fraction
from itertools import product
import json
from math import exp, pi
from pathlib import Path

import numpy as np

from .. import candidate as law
from ..quantum.instrument import Branch, event
from ..receipts import same
from . import current
from .release import touch

RECEIPT = Path(__file__).with_suffix(".json")
PEERS = ({0: 6, 1: 1, 5: 4}, {0: 2, 1: 0, 5: 5})
KEEP = [5 * i + j for i, j in product(range(3), repeat=2)]
WORDS = current.words(2)


def certificate(sign, turns, source, ready):
    # Changing Q multiplies a ready operator by one nonzero scalar.
    # Strip it for this rank calculation, using current.frame() at Q=3.5.
    inputs = []
    effects = []
    for word in WORDS:
        step = np.eye(5, dtype=object)
        for port in word:
            step = turns[port, sign] @ ready @ step
        x = current.coordinates(turns[1, -sign] @ ready @ step @ source)
        inputs.append([x[k] for k in KEEP] + [x[18] + x[24]])
        # Sum the quadratic forms of all rows for the final ready effect.
        y = np.asarray([current.coordinates(row) for row in ready @ step], dtype=object).sum(0)
        effects.append([y[k] for k in KEEP] + [y[18]])
    current.certify_span(inputs)
    current.certify_span(effects)


def prepare(graph, sign):
    loads = np.ones(20, int)
    loads[0] += sign
    sim = law.ExponentialRepair(loads, *graph)
    sim.hands[1:] = np.eye(5)[4]
    return sim


def setting(sim, address, port, move=False):
    peer = PEERS[address][port]
    pair = tuple(sorted((address, peer)))
    choice = int((sim.load[address] == 2) == (address < peer))
    op = event(sim, pair, choice ^ int(move))
    assert sim.mesh.port[op.index] == port
    return op, peer


def probability(sim, ops):
    active = {1}
    chance = Fraction(1)
    for op in reversed(ops):
        active.update(sim.actors(op))
        chance *= Fraction(13, 1200) / touch(sim, active)
    return float(chance)


def run(graph, sign, x, v):
    sim = prepare(graph, sign)
    weights = 1.0
    peers = 1.0
    ops = []
    for home, word in enumerate((x + (1,), v)):
        for i, port in enumerate(word):
            move = home == 0 and i == len(x)
            op, peer = setting(sim, home, port, move)
            ops.append(op)
            q = sim.reserve2[peer] / 2
            key = (0, 0, 2, 4) if move else (0, 0)
            row, replies = sim.compare(op, Branch(key))
            assert row["outcome"] == "odd"
            assert (row["before"]["load"] != row["after"]["load"]) == move
            peers *= exp((law.GAMMA - q) / 16)
            if move:
                assert replies[-1]["home"] == 0 and sim.load[1] == 1 + sign
                peers *= replies[2]["probabilities"][2] * replies[3]["probabilities"][4]
            weights *= float(np.prod([r["probabilities"][k] for r, k in zip(replies, key, strict=True)]))
    # Terminal readiness at 1 is identical on every kind of next question.
    _, answers = sim.compare(event(sim, (1, 2), 0, "reserve"), Branch((0, 0)))
    weights *= answers[0]["probabilities"][0]
    return weights / peers, probability(sim, ops) * weights


def measured(graph, sign, turns, source, ready):
    certificate(sign, turns, source, ready)

    def path(q, word):
        m = current.as_complex(ready) * np.exp((-0.5 + 1j) * (q - 3.5) / 16)
        z = np.eye(5)
        for port in word:
            z = current.as_complex(turns[port, sign]) @ m @ z
        return m @ z

    bridge = current.as_complex(turns[1, -sign])
    sources = np.array([bridge @ path(19, x) @ current.as_complex(source) for x in WORDS])
    tests = np.array([path(18.5, v) for v in WORDS])
    predicted = (abs(tests @ sources.T) ** 2).sum(axis=1)
    records = np.array([[run(graph, sign, x, v) for x in WORDS] for v in WORDS])
    np.testing.assert_allclose(records[:, :, 0], predicted, rtol=1e-12, atol=1e-14)
    singular = np.linalg.svd(records[:, :, 0], compute_uv=False)
    assert singular[9] > 1e-9 and singular[10] < 1e-14
    return dict(
        sign=sign,
        certified_rank=10,
        checks=len(WORDS) ** 2,
        smallest_nonzero=float(singular[9]),
        min_joint=float(records[:, :, 1].min()),
        max_joint=float(records[:, :, 1].max()),
        joint_per_trillion=(records[:, :, 1] * 1e12).tolist(),
    )


def return_probe(graph, sign):
    # Phase 0 prepares a superposition on the single. Its second transfer
    # is the positive link control on the hand opposite to the moving sign.
    sim = prepare(graph, sign)
    bridge, _ = setting(sim, 0, 1, True)
    _, read = sim.compare(bridge, Branch((0, 0, 2, 0)))
    weight = float(np.prod([r["probabilities"][i] for r, i in zip(read, (0, 0, 2, 0), strict=True)]))
    assert read[-1]["home"] == 0
    back, _ = setting(sim, 1, 1, True)
    e = int(sim.electric[bridge.index])
    assert e == -sign
    ray = sim.hands[0]
    step = sim.readiness_amplitudes(sim.store_levels(0))[1][0]
    turn = law.pulse(1, (2 * back.choice - 1) * pi / 6)
    unlinked = turn @ (ray * step)
    work = np.sqrt((1 - law.STRENGTH) / 3 + law.STRENGTH * (law.GROUP == 3))

    def predict(link):
        z = unlinked * work * np.exp(1j * link * np.array([1 / 3] * 3 + [-0.5] * 2) / 3)
        weights = abs(law.basis(1).conj().T @ z) ** 2
        return weights / weights.sum()

    actual = predict(e)
    without = predict(0)
    row, read = sim.compare(back, Branch((0, 0, 2)))
    assert row["outcome"] == "odd" and sim.load[0] == 1 + sign and read[-1]["home"] == 1
    np.testing.assert_allclose(read[-1]["probabilities"], actual, atol=1e-12, rtol=0)
    assert abs(actual[0] - without[0]) > 0.001
    weight *= float(np.prod([r["probabilities"][i] for r, i in zip(read[:3], (0, 0, 2), strict=True)]))
    # Remove just the sign's return link. Every labelled hand effect on
    # the 13 continuation words agrees, including noncommuting turns.
    original = sim.hands[0].copy()
    cleared = original * np.exp(1j * e * np.array([1 / 3] * 3 + [-0.5] * 2) / 3)
    m = np.diag(sim.readiness_amplitudes(sim.store_levels(0))[1][0])
    for word in WORDS:
        test = np.eye(5)
        for p in word:
            test = law.pulse(p, sign * pi / 6) @ m @ test
        np.testing.assert_allclose(
            np.linalg.norm(m @ test @ original), np.linalg.norm(m @ test @ cleared), atol=1e-13, rtol=0
        )
    return dict(
        incoming_edge=e,
        selection_probability=weight * probability(sim, [bridge, back]),
        opposite_hand_phase0=float(actual[0]),
        opposite_hand_unlinked=float(without[0]),
    )


def collect():
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    graph = law.graph()
    turns, source, ready, _ = current.frame()
    panels = [measured(graph, s, turns, source, ready) for s in (-1, 1)]
    controls = [return_probe(graph, s) for s in (-1, 1)]
    return dict(port_words=[list(w) for w in WORDS], panels=panels, opposite_hand=controls)


def verify():
    data = collect()
    if not same(data, json.loads(RECEIPT.read_text())):
        raise ValueError("Travelling current comparison changed")
    return data


if __name__ == "__main__":
    print(json.dumps(verify(), indent=2))
