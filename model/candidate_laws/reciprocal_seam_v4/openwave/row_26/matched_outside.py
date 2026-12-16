"""Hold the outside frequency fixed and predict the GABJ entropy from terminal bins."""

import json
from math import exp, log, sqrt
from pathlib import Path

import numpy as np

from ..row_04 import rail_tag as rt

OUT = Path(__file__).with_suffix(".json")
INPUT = OUT.with_name("matched_outside_input.json")
INSIDE = [rt.NAMES.index(c) for c in "GABJ"]
OUTSIDE = [i for i in range(11) if i not in INSIDE]


def coarse(p):
    return np.r_[p[INSIDE], p[OUTSIDE].sum()]


def h(x):
    return -x * log(x) if x > 0 else 0.0


def H(record):
    return sum(map(h, record))


def box(record, eps):
    # Five separate binomial marginals, including the pooled outside indicator.
    lo, hi = record - eps, record + eps
    assert min(lo) > 0 and max(hi) < 1
    return [
        sum(min(h(x), h(y)) for x, y in zip(lo, hi, strict=True)),
        sum(h(min(y, max(x, exp(-1)))) for x, y in zip(lo, hi, strict=True)),
    ]


def decode(data):
    ids, reg = rt.inputs()
    assert data["guide"] == ids and data["rail_sha256"] == reg["rail_sha256"]
    assert reg["denominator"] == data["den"]
    result = {}
    for tap, code in zip("PQ", rt.codes(reg), strict=True):
        assert len(code) == 11
        results = []
        for trial in data["trials"][tap]:
            counts = np.zeros(11, dtype=int)
            for v, n in trial:
                counts[code[v]] += n
            assert counts.sum() == data["shots"]
            results.append(counts / data["shots"])
        result[tap] = results
    return result


def transfer():
    model, order = rt.guide(1)
    U = np.column_stack([model.evolve(5, np.eye(11)[i])[order] for i in order])
    return abs(U @ U) ** 2, abs(U @ U @ U) ** 2


def report():
    data = json.loads(INPUT.read_text())
    record = decode(data)
    T, later = transfer()
    G, J, D = [coarse(T[:, rt.NAMES.index(c)]) for c in "GJD"]
    alpha = (G[-1] - J[-1]) / (D[-1] - J[-1])
    assert 0 < alpha < 1
    match = (1 - alpha) * J + alpha * D
    ref = coarse(np.ones(11) / 11)
    sigma = G - match
    loss = (ref[-1] - G[-1]) * log(7)
    slope = -sigma @ np.log(match)
    # 44 individual frequencies and two pooled outside indicators on the second return.
    eps = sqrt(log(2 * 46 / 0.0005) / (2 * data["shots"])) + 1e-10
    panels = {}
    for name, (s, t) in record.items():
        first = coarse(s)
        err = max(
            abs(first[-1] - G[-1]), max(abs(T[:, 0] - s)), max(abs(later[:, 0] - t))
        )
        assert err < eps
        bounds = box(first, eps)
        lost = [(ref[-1] - first[-1] + k * eps) * log(7) for k in (-1, 1)]
        panels[name] = dict(
            outer=first[-1],
            gain=[x - H(ref) for x in bounds],
            lost=lost,
            extra=[x - H(match) for x in bounds],
            L=[s[9], t[9]],
            max_error=err,
        )
    return dict(
        shots=data["shots"],
        epsilon=eps,
        panels=panels,
        launch_D=alpha,
        reference=ref.tolist(),
        G=G.tolist(),
        matched=match.tolist(),
        loss=loss,
        gain=H(G) - H(ref),
        relative_entropy=G @ np.log(G / ref),
        matched_gain=H(G) - H(match),
        matched_slope=slope,
        control_L=(1 - alpha) * T[9, 7] + alpha * T[9, 4],
        fixed_mix_cost=abs(((D[-1] + 8 * J[-1]) / 9 - G[-1]) * log(7)),
    )


if __name__ == "__main__":
    OUT.write_text(json.dumps(report(), indent=2) + "\n")
