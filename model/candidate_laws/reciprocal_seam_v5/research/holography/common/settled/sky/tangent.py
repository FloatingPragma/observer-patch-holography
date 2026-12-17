"""A fixed regional comparison for a moving preparation. No aperture tag."""

import json
from fractions import Fraction as F

import numpy as np
from scipy.stats import entropy

from ..ports import channel
from ..skystress import sorter
from . import balls, report, sky

SEED = 202612171223
N = 1 << 25
B = F(9, 32)
BITS = [3] * 6 + [1] * 3 + [0] * 10
WORDS = [1 << d for d in BITS]
# Rows for a blank, A and C. Each routes 32 equally likely private draws.
ROUTER = np.array(
    [
        [1] * 4 + [8] * 2 + [2] * 3 + [0] * 4 + [1] * 6,
        [8] * 4 + [0] * 15,
        [0] * 9 + [8] * 4 + [0] * 6,
    ]
)


def apparatus():
    # After the read, park at D, clearing C on each sharp endpoint.
    for pos in range(4):
        order = list(range(6))
        order[0], order[pos] = order[pos], order[0]
        parked = sky.product(sky.permutation(order))[:, pos]
        assert abs(abs(parked[0]) - 1) < 1e-12
    v = channel.ket([0, 1, 0])
    turn = channel.apply(v, (0, 1), 1)
    assert abs(channel.position(turn, 0) - 0.5) < 1e-12
    for start in (v, channel.apply(channel.ket([1, 0, 0]), (0, 1), 2)):
        assert abs(channel.position(start, 1) - 1) < 1e-12
    transcripts = [report.send(tuple(map(int, f"{i:05b}"))) for i in range(19)]
    assert len(set(transcripts)) == 19
    assert all(w[1::2] == (0,) * 5 for w in transcripts)
    assert list(ROUTER @ BITS) == [66, 96, 0]
    return {
        "receiver": sky.s.SHORT + report.R,
        "preparation": report.ready((1, 1)),
        "routing": ROUTER.tolist(),
        "possibilities": WORDS,
        "transcripts": transcripts,
    }


def counts(q, x, y, z, router=ROUTER):
    assert 0 < q < 1 and x**2 + y**2 + z**2 < 1
    inp = (1 - q, q * (1 + z) / 2, q * (1 - z) / 2)
    prob = [
        sum(p * int(k) for p, k in zip(inp, row, strict=True)) / 32 for row in router.T
    ]
    assert sum(prob) == 1
    edge = sum(v * n for v, n in zip(prob, BITS, strict=True))
    a = q * (x * x + y * y + z * z)
    slack = a + F(33, 16) - edge
    if router is ROUTER:
        assert slack == q * (x * x + y * y + (z - F(3, 4)) ** 2)
    return inp, prob, a, edge, slack


def trial(q, x, y, z, rng):
    inp, p, a, edge, slack = counts(q, x, y, z)
    incoming = rng.multinomial(N, np.array(inp, float))
    table = rng.multinomial(incoming, ROUTER / 32)
    public = table.sum(axis=0)
    private = [
        rng.multinomial(n, np.full(w, 1 / w)).tolist()
        for n, w in zip(public, WORDS, strict=True)
    ]
    pred = np.array(p, float)
    assert abs(public / N - pred).max() < 0.0008
    assert all(
        abs(np.array(group) / N - v / m).max() < 0.0008
        for group, v, m in zip(private, pred, WORDS, strict=True)
    )
    ref = np.array(WORDS) / 64
    assert (
        abs(entropy(pred, base=2) + float(edge) + entropy(pred, ref, base=2) - 6)
        < 1e-12
    )
    return {
        "input": list(map(str, [q, x, y, z])),
        "area_over_4piL2": str(a),
        "edge_change_bits": str(edge - F(75, 32)),
        "unused_bits": str(slack),
        "entropy_bits": float(entropy(pred, base=2)),
        "incoming": incoming.tolist(),
        "public": public.tolist(),
        "outside_completions": private,
        "observed_entropy_bits": float(entropy(public, base=2)),
        "observed_edge_bits": float(public @ BITS / N),
    }


def run():
    receipt = sky.registration()
    crossed = sorter.crossed()
    q0, r0 = F(1, 2), F(3, 4)
    _, ref, _, _, _ = counts(q0, 0, 0, r0)
    assert [p * 64 for p in ref] == WORDS
    pooled = ROUTER.copy()
    pooled[1:] = (7 * ROUTER[1] + ROUTER[2]) // 8
    assert counts(q0, 0, 0, r0, pooled)[1] == ref
    assert counts(q0, 0, 0, F(7, 8), pooled)[1] == ref
    rng = np.random.default_rng(SEED)
    records = [trial(q0, 0, 0, z, rng) for z in (r0, F(7, 8), F(19, 32))]
    records.append(trial(q0, F(1, 16), 0, r0, rng))
    records.append(trial(F(3, 8), 0, 0, r0, rng))
    slope = balls.slope(float(r0))
    return {
        "manifest": receipt["manifest"],
        "extract": receipt["extract"],
        "apparatus": apparatus(),
        "seed": SEED,
        "trials": N,
        "records": records,
        "fixed_echo_controls": crossed,
        "pooled_change_on_motion": "0",
        "entropy_per_p_nats": slope["entropy_slope"],
        "pooled_entropy_per_p_nats": float(B * np.log(2)),
    }


if __name__ == "__main__":
    print(json.dumps(run(), indent=2))
