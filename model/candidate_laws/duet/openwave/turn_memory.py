"""How much information survives a paid return and repeated turns?"""

from fractions import Fraction
import json
from math import comb, exp, pi, prod, sin, sqrt
from pathlib import Path

import numpy as np

from .. import candidate as law
from ..quantum.instrument import Branch, event
from ..receipts import same
from . import central, current
from .release import touch

RECEIPT = Path(__file__).with_suffix(".json")
N = 12
ERROR = 3e-5


def close(x, y):
    np.testing.assert_allclose(x, y, atol=2e-12, rtol=0)


def history(graph, level, ray, k, moving=True, skip=False):
    """Keep full word rates. Sum other tags on factorized outputs."""
    sim = central.opening(graph)
    sim.hands[0] = ray
    offers = []
    readings = []
    chance = 1.0

    def ask(op, outcome, key=(0, 0)):
        nonlocal chance
        offers.append(op)
        record, replies = sim.compare(op, Branch(key))
        assert record["outcome"] == outcome
        chance *= prod(
            r["probabilities"][a] for r, a in zip(replies[:2], key, strict=True)
        )
        before_tag = replies[:-1] if outcome == "strict" else replies
        for r in before_tag:
            readings.extend(r["probabilities"])
        return replies

    original = sim.reserve2.copy()
    for op in central.block(sim, moving):
        reports = ask(op, "odd" if moving else "transferred")
        if len(reports) > 2:
            close(reports[-1]["probabilities"][4], 1)
    assert np.array_equal(sim.reserve2, original) and np.array_equal(
        sim.load, sim.initial
    )
    assert not sim.electric.any()
    for _ in range(k):
        op = event(sim, (0, 1), 0)
        if skip:
            ask(op, "waiting", (0, 1))
        else:
            ask(op, "odd")
    ask(event(sim, (1, 2), 1), "odd")
    reports = ask(event(sim, (0, 1), 1), "strict")
    assert reports[3]["home"] == reports[-1]["home"] == 1
    close(
        reports[3]["probabilities"],
        np.array([2, 11, 2] if level == 1 else [2, 2, 11]) / 15,
    )
    tags = np.array(reports[-1]["probabilities"])
    pending = set()
    mass = Fraction(1)
    for op in reversed(offers):
        pending.update(sim.actors(op))
        mass *= (Fraction(13, 1200) if op.kind == "load" else Fraction(1, 600)) / touch(
            sim, pending
        )
    return float(mass), chance, tags, readings


def panel(graph, turn, level):
    source = np.eye(5)[level]
    p = exp(((1 if level == 1 else law.GAMMA) - 3.5) / 16)
    q = exp((law.GAMMA - 3.5) / 16)
    step = float(Fraction(13, 1200) / touch(central.opening(graph), {0, 1, 2})) * p * q
    rates = []
    controls = []
    for k in range(2 * N - 1):
        offer, chance, tags, _ = history(graph, level, source, k)
        if not k:
            base = offer * chance
        close(offer * chance / (base * step**k), 1)
        close(tags[level + 1], sin((1 - k) * pi / N) ** 2)
        close(tags[4 if level == 1 else 2], 0)
        rates.append(
            dict(k=k, proposals=offer, answers=chance, tag2=tags[2], tag4=tags[4])
        )
    # Two equal-population openings. These rotations are preparations,
    # independent of the single sharp opening in the memory bound.
    plus, minus = [np.linalg.matrix_power(turn, a) @ source for a in (3, -3)]
    close(abs(plus) ** 2, abs(minus) ** 2)
    close(np.vdot(plus, minus), 0)
    for k, moving, skip in [
        (0, True, False),
        (1, True, False),
        (4, True, False),
        (10, True, False),
        (4, False, False),
        (4, True, True),
    ]:
        a, b = [history(graph, level, ray, k, moving, skip) for ray in (plus, minus)]
        close(a[0] / b[0], 1)
        close(a[1], b[1])
        close(a[3], b[3])
        prob = [x[2][level + 1] for x in (a, b)]
        close(prob, [sin((1 - (0 if skip else k) + j) * pi / N) ** 2 for j in (3, -3)])
        controls.append(
            dict(
                k=k,
                trip=moving,
                skip=skip,
                yield_per_opening=a[0] * a[1],
                plus=prob[0],
                minus=prob[1],
            )
        )
    return dict(level=level, base=base, step=step, rates=rates, controls=controls)


def witness(panels):
    # Row scaling depends only on the past, column scaling only on the future.
    table = np.zeros((2 * N, 2 * N))
    for row, x in enumerate(panels):
        for col, y in enumerate(panels):
            for i in range(N):
                for target in range(N):
                    j = (1 - target) % N
                    item = x["rates"][i + j]
                    raw = (
                        item["proposals"]
                        * item["answers"]
                        * item["tag" + str(y["level"] + 1)]
                    )
                    value = raw / (x["base"] * x["step"] ** i * y["step"] ** j)
                    table[N * row + i, N * col + target] = value
    expected = np.sin(np.subtract.outer(np.arange(N), np.arange(N)) * pi / N) ** 2
    close(table, np.kron(np.eye(2), expected))
    # A nonnegative realization of the two selected terminal rates.
    transition = np.zeros((2 * N, 2 * N))
    output = np.zeros((2 * N, 2))
    for group, panel in enumerate(panels):
        for index in range(N):
            start = N * group + index
            transition[start, N * group + (index + 1) % N] = panel["step"]
            output[start, group] = 0.5 * sin((1 - index) * pi / N) ** 2
    assert np.all(transition.sum(axis=1) + output.sum(axis=1) <= 1)
    for group, panel in enumerate(panels):
        state = 2 * panel["base"] * np.eye(2 * N)[group * N]
        assert state.sum() <= 1
        for item in panel["rates"]:
            scale = item["proposals"] * item["answers"]
            close((state @ output) / scale, [item["tag2"], item["tag4"]])
            state = state @ transition
    smallest = sin(pi / N) ** 2
    threshold = sqrt(ERROR * (1 + ERROR))
    assert (smallest - ERROR) / 11 > threshold
    assert comb(5, 2) < N <= comb(6, 3)
    return dict(
        smallest_positive=smallest,
        scaled_error=ERROR,
        threshold=threshold,
        robust_per_block=6,
        robust_combined=12,
        exact_homogeneous=24,
    )


def collect():
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    graph = law.graph()
    turns, _, _, _ = current.frame()
    turn = current.as_complex(turns[1, 1])
    panels = [panel(graph, turn, level) for level in (1, 3)]
    return dict(panels=panels, witness=witness(panels))


def verify():
    result = collect()
    stored = json.loads(RECEIPT.read_text())
    if not same(result, stored):
        raise ValueError("Turn and detector rates changed")
    for panel_a, panel_b in zip(result["panels"], stored["panels"], strict=True):
        for key, field in (("rates", "proposals"), ("controls", "yield_per_opening")):
            a, b = ([r[field] for r in panel[key]] for panel in (panel_a, panel_b))
            np.testing.assert_allclose(a, b, rtol=1e-10, atol=0)
    witness(stored["panels"])
    return result


if __name__ == "__main__":
    print(json.dumps(verify(), indent=2))
