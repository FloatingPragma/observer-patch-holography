"""Compare the native readout for identical turns and varying ready ticks."""

from fractions import Fraction as F
import json
from pathlib import Path

import numpy as np

from .. import candidate as duet
from ..receipts import same
from .release import opening, touch
from .phase import ray

RECEIPT = Path(__file__).with_suffix(".json")


def branch(graph, prefix, probe, final_work):
    law = opening(graph)
    e = np.eye(5, dtype=complex)
    law.hands[0] = ray(1) if probe is None else (e[0] + probe * e[3]) / np.sqrt(2)
    first = touch(law, {0, 1, 2})
    second = touch(law, {1, 2})
    weight = 1.0
    # A prefix symbol says whether 0 is ready. Home 6 is ready either way.
    for symbol in prefix:
        event = duet.Opportunity("reserve", law.mesh.pair.tolist().index([0, 6]), 1)
        answers = [{"answer": "ready" if symbol == "R" else "wait"}, {"answer": "ready"}]
        record, replies = law.compare(event, recorded_choices=answers)
        assert record["outcome"] == ("empty_reserve" if symbol == "R" else "waiting")
        weight *= (
            float(F(1, 600) / first)
            * replies[0]["probabilities"][int(symbol == "W")]
            * replies[1]["probabilities"][0]
        )
    for a, b, choice, work in [(0, 1, 1, [3, 4]), (1, 2, 0, [3, final_work, 4, 0])]:
        event = duet.Opportunity("load", law.mesh.pair.tolist().index([a, b]), choice)
        settings = [{"answer": value} for value in ["ready", "ready", *work]]
        record, replies = law.compare(event, recorded_choices=settings)
        assert record["outcome"] == ("odd" if a == 0 else "strict")
        weight *= (
            float(F(13, 1200) / (first if a == 0 else second))
            * replies[0]["probabilities"][0]
            * replies[1]["probabilities"][0]
        )
    work, phase = replies[3], replies[-1]
    assert work["kind"] == "work" and phase["kind"] == "phase" and work["home"] == phase["home"] == 2
    assert phase["analyser"] == "native"
    return weight, work["probabilities"][duet.LEVELS.index(final_work)], np.array(phase["probabilities"])


def native(graph, prefix, probe):
    outcomes = np.zeros(5)
    for k in duet.LEVELS:
        weight, w, phase = branch(graph, prefix, probe, k)
        outcomes += w * phase
    np.testing.assert_allclose(sum(outcomes), 1, rtol=0, atol=1e-12)
    return weight, outcomes


def collect():
    if not __debug__:
        raise RuntimeError("Run with Python assertions enabled")
    graph = duet.graph()
    rows = []
    for prefix in ("", "W", "R", "RR", "RW", "WR"):
        single_prob, control = native(graph, prefix, None)
        word_prob, x = native(graph, prefix, 1)
        other_prob, y = native(graph, prefix, 1j)
        np.testing.assert_allclose(word_prob, other_prob, rtol=0, atol=1e-15)
        z = complex(x[0] - x[3], -(y[0] - y[3]))
        assert abs(z) > 0.01
        if not prefix:
            reference = z
            reference_control = control
        angle = np.angle(z / reference)
        np.testing.assert_allclose(control, reference_control, rtol=0, atol=1e-12)
        np.testing.assert_allclose(
            angle, -duet.BETA * duet.GAMMA * prefix.count("R"), rtol=0, atol=1e-12
        )
        rows.append(
            dict(
                prefix=prefix,
                sender_tick_at_swap=1 + prefix.count("R"),
                upper_word_probability=round(single_prob, 15),
                upper_p4=round(float(control[4]), 12),
                mixed_word_probability=round(word_prob, 15),
                mixed_native_contrasts=[round(z.real, 12), round(-z.imag, 12)],
                mixed_angle_change=round(float(angle), 12),
            )
        )
    return dict(increment_per_ready=-round(duet.BETA * duet.GAMMA, 12), trials=rows)


def verify():
    result = collect()
    if not same(result, json.loads(RECEIPT.read_text())):
        raise ValueError("Tick comparison changed")
    return result


if __name__ == "__main__":
    print(json.dumps(verify(), indent=2))
