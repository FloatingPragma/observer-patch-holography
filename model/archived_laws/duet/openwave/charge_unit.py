"""Joint threshold, payment and travelling phase reader on one L0 circuit."""

from fractions import Fraction
import json
from math import ceil, prod, sqrt
from itertools import combinations
from pathlib import Path

import numpy as np

from .. import candidate as d
from ..quantum.instrument import Branch, event
from ..receipts import same
from . import loop, return_calibration

RECEIPT = Path(__file__).with_suffix(".json")


def trial(graph, label, t, axis, slots):
    s = 1 if label >= 0 else -1
    law = loop.preparation(graph, s, t, axis)
    law.reserve2.fill(38)
    law.reserve2[0] = 8
    law.energy2 = law.total()
    law.check()
    ops = []
    ticks = [0] * 20
    mass = 1.0

    def ask(op, key, outcome):
        nonlocal mass
        row, answers = law.compare(op, Branch(key))
        if outcome == "final":
            if row["outcome"] == "insufficient_reserve":
                return None
            assert row["outcome"] == "odd"
        elif outcome == "attempt":
            assert row["outcome"] in ("odd", "insufficient_reserve")
            if row["outcome"] == "odd":
                return None
        else:
            assert row["outcome"] == outcome
        mass *= prod(a["probabilities"][k] for a, k in zip(answers, key, strict=True))
        for h, k in zip(law.actors(op), key[: len(law.actors(op))], strict=True):
            ticks[h] += int(k == 0)
        ops.append(op)
        before = row["before"]["reserve2"]
        after = row["after"]["reserve2"]
        if outcome == "odd":
            assert before[0] - after[1] == before[1] - after[0]
        assert (sum(before) - sum(after)) % 2 == 0
        return (sum(before) - sum(after)) // 2

    path = {0: (9, 18, 8), 1: loop.SOURCE, 2: loop.SOURCE + (18, 9, 2, 3, 8)}[
        abs(label)
    ]
    written = []
    for i, j in zip(path, path[1:]):
        cost = ask(loop.move(law, i, j, s), loop.OUT, "odd")
        if (i, j) == (2, 3):
            written.append(cost)
    assert written == [1, 3][: abs(label)]
    ask(loop.FACE, (0, 0, 0, 0, 1), "waiting")
    boundary = len(ops)
    for i, j in [(0, 1), (1, 2)]:
        assert ask(loop.move(law, i, j, t), loop.OUT, "odd") == 1
    assert law.reserve2[2] == 6
    move = loop.move(law, 2, 3, t)
    prices = []
    for _ in range(5):
        # Matching this many joint refusals, then padding with partner waits,
        # keeps the travelling clock fixed across the predicted thresholds.
        if len(prices) < slots:
            prices.append(int(law.reserve2[2]))
            if ask(move, (0, 0), "attempt") is None:
                return None
            ask(event(law, (2, 3), 1, "reserve"), (0, 0), "transferred")
        else:
            ask(move, (0, 1), "waiting")
            ask(event(law, (2, 3), 1, "reserve"), (0, 1), "waiting")
    start = int(law.reserve2[2])
    crossing = ask(move, loop.OUT, "final")
    if crossing is None:
        return None
    assert prices == list(range(6, 6 + max(crossing, 0))) and start == 6 + len(prices)
    for _ in range(2):
        ask(event(law, (2, 3), 0, "reserve"), (0, 0), "transferred")
    for i, j in [(3, 4), (4, 0)]:
        assert ask(loop.move(law, i, j, t), loop.OUT, "odd") == 1
    assert ticks[0] == 2 and ticks[6] == 0
    op = event(law, (0, 6), 0)
    hit, phase, _ = loop.terminal(law, op, 0, 0, False)
    ops.append(op)
    mass *= hit * loop.settings(law, ops[:boundary], ops[boundary:])
    assert mass > 0
    return (
        dict(
            deposits=written,
            refused_at_2Q=prices,
            open_at_2Q=start,
            crossing=crossing,
            ticks_before_read=[ticks[h] for h in (0, 2, 3, 6)],
        ),
        float(phase @ loop.X),
        mass,
    )


def collect():
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    theta = return_calibration.verify()["angle"]
    graph = d.graph()
    results = []
    blanks = {}
    for t in (1, -1):
        for label in (0, 1, -1, 2, -2):
            # Select by the actual pattern of refusals. All six lists are
            # tested, independently of the crossing debit and source label.
            accepted = [
                [trial(graph, label, t, axis, k) for k in range(6)] for axis in range(2)
            ]
            [(invoice, x, p)], [(other, y, q)] = [
                [r for r in panel if r] for panel in accepted
            ]
            assert invoice == other
            np.testing.assert_allclose(p / q, 1, atol=1e-12, rtol=0)
            z = complex(x, -y)
            if label == 0:
                assert abs(z) > 0.05
                blanks[t] = z
            unit = Fraction(invoice["crossing"] - 1, 2 * t)
            assert unit**2 == sum(invoice["deposits"])
            assert unit.denominator == 1 and int(unit) == label
            ratio = z / blanks[t]
            np.testing.assert_allclose(
                ratio, np.exp(1j * theta * float(unit)), atol=1e-12, rtol=0
            )
            results.append(
                dict(
                    probe=t,
                    **invoice,
                    from_work=int(unit),
                    contrasts=[x, y],
                    phase_angle=float(np.angle(ratio)),
                    joint_match=p,
                )
            )
    # A continuous field with finer reserves is a rival apparatus, not a native arm.
    controls = []
    for name, u in (("half", 0.5), ("third", 1 / 3), ("sqrt2", sqrt(2))):
        z = blanks[1] * np.exp(1j * theta * u)
        controls.append(
            dict(
                signal=name,
                self_work=u * u,
                positive_probe_work=1 + 2 * u,
                first_open_2Q=6 + ceil(1 + 2 * u),
                contrasts=[float(z.real), float(-z.imag)],
            )
        )
    half = controls[0]
    assert half["positive_probe_work"] == 2 and half["self_work"] == 0.25
    assert all(
        abs(complex(*c["contrasts"]) - complex(*r["contrasts"])) > 0.001
        for c in controls
        for r in results
        if r["probe"] == 1
    )
    mixtures = []
    for n in (2, 3):
        fraction = 1 / n
        a, b = results[:2]
        m = [sum(r["deposits"]) for r in (a, b)]

        def mix(x, y):
            return (1 - fraction) * x + fraction * y

        ratio = mix(1, complex(*b["contrasts"]).conjugate() / blanks[1])
        strength = (mix(a["crossing"], b["crossing"]) - 1) / 2
        assert abs(strength - fraction) < 1e-12
        assert abs(ratio) < 0.995
        # At fixed fractional mean the least earlier work is an affine
        # program with two equalities. Check every two-point extremum here.
        mean = Fraction(1, n)
        extremes = []
        for left, right in combinations(
            sorted(results[:5], key=lambda r: r["from_work"]), 2
        ):
            i, j = left["from_work"], right["from_work"]
            if i < mean < j:
                weight = (mean - i) / (j - i)
                earlier = (1 - weight) * sum(left["deposits"]) + weight * sum(
                    right["deposits"]
                )
                extremes.append((earlier, [i, j]))
        assert min(extremes) == (mean, [0, 1])
        assert all(u > mean for u, _ in sorted(extremes)[1:])
        mixtures.append(
            dict(
                positive_fraction=fraction,
                tested_supports=len(extremes),
                unique_minimum_support=min(extremes)[1],
                minimum_excess=str(mean * (1 - mean)),
                mean_transfer=strength,
                mean_self_work=mix(*m),
                excess=mix(*m) - strength**2,
                visibility=float(abs(ratio)),
                angle=float(np.angle(ratio)),
            )
        )
    return dict(
        angle_unit=theta,
        matched=results,
        finer_price_controls=controls,
        mixtures=mixtures,
    )


def verify():
    data = collect()
    if not same(data, json.loads(RECEIPT.read_text())):
        raise ValueError("Charge unit comparison changed")
    return data


if __name__ == "__main__":
    print(json.dumps(verify(), indent=2))
