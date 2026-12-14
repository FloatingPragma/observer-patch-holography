"""Separate overlapping replies on five faces and predict a sixth contact."""

from collections import defaultdict
from fractions import Fraction as F
from hashlib import sha256
import json
from pathlib import Path

from . import optical_control as o

OUT = Path(__file__).with_suffix(".json")
# Align amplitudes by the first effect at the aperture, not by source time.
FACES = (257, 255, 256, 234, 248)
SHIFTS = (0, 1, 1, 0, 0)
STOPS = 6
THREE = {257: (2, F(-2, 81)), 255: (0, F(1)), 256: (0, F(1, 2))}
ONE = {234: (2, F(1, 81))}
ALL = {**THREE, **ONE, 248: (2, F(1, 162))}


def evolve(chart, settings=None, impulse=None, cut=False):
    """Unit signed response. Tap a raw flux after the step, then add to q."""
    q, p = defaultdict(F), defaultdict(F)
    if impulse is None:
        q[251] = F(1)
    taps, observations, added = [], [], []
    for n in range(STOPS + 2):
        if n:
            electric = defaultdict(F)
            for j, v in q.items():
                if v:
                    for k, s in chart.curl[j].items():
                        electric[k] += s * v
            for k, v in electric.items():
                if v and not (cut and k == 888):
                    for j, s in chart.sides[k]:
                        p[j] -= s * v / 3
            for j, v in p.items():
                q[j] += v / (3 * chart.areas[j])
        taps.append({j: p[j] for j in FACES})
        writes = defaultdict(F)
        if settings and n:
            for j, (delay, gain) in settings.items():
                if n > delay:
                    writes[j] = gain * taps[n - delay][j]
        if impulse is not None and n == 0:
            writes[impulse] = F(1)
        for j, v in writes.items():
            q[j] += v
        added.append(writes)
        observations.append(
            [
                q[257] - q[251],
                q[234] - q[251],
                q[248] - q[251],
                p[251],
                q[236] - q[251],
                q[232] - q[257],
            ]
        )
    return observations, added


def aligned(raw, n):
    return raw[n][:3] + raw[n + 1][3:5] + [raw[n][5]]


def solve(x, w, v, p, y):
    c = 3 * p - x - w - 2 * v
    b = 9 * y + c + 2 * v
    return [x - b - c, b, c, w, v]


def kernels(chart):
    result = []
    for j, d in zip(FACES, SHIFTS, strict=True):
        rows, _ = evolve(chart, impulse=j)
        if d:
            assert not any(rows[0]) and not any(rows[1][3:5])
        kernel = [[9**d * u for u in aligned(rows, t + d)] for t in range(STOPS)]
        assert solve(*kernel[0][:5]) == [int(j == k) for k in FACES]
        result.append(kernel)
    return result


def decode(kernel, records):
    """Triangular causal inverse. No use of the 697 reading."""
    inputs, predictions = [], []
    for n, row in enumerate(records):
        prior = [
            sum(
                a * kernel[j][n - h][r]
                for h, past in enumerate(inputs)
                for j, a in enumerate(past)
            )
            for r in range(6)
        ]
        now = solve(*(row[r] - prior[r] for r in range(5)))
        inputs.append(now)
        predictions.append(prior[5] + now[1] - sum(now[:3]))
    return inputs, predictions


def budgets(kernel):
    """Exact row l1 norms of the causal inverse and held predictor."""
    gains = [[F(0)] * 6 for _ in range(STOPS)]
    for i in range(5):
        records = [[F(n == 0 and j == i) for j in range(5)] for n in range(STOPS)]
        data, prediction = decode(kernel, records)
        for n, (xs, v) in enumerate(zip(data, prediction, strict=True)):
            for j, x in enumerate([*xs, v]):
                gains[n][j] += abs(x)
    total = [F(0)] * 6
    rows = []
    for g in gains:
        total = [a + b for a, b in zip(total, g, strict=True)]
        rows.append([int(-(-x // 1)) for x in total])
    return rows


def trial(chart, kernel, settings, cut):
    active, writes = evolve(chart, settings=settings, cut=cut)
    blank, _ = evolve(chart, cut=cut)
    records = [
        [x - y for x, y in zip(aligned(active, n), aligned(blank, n), strict=True)]
        for n in range(1, STOPS + 1)
    ]
    data, held = decode(kernel, records)
    if not cut:
        for n, xs in enumerate(data, 1):
            assert xs == [
                writes[n - d][j] / 9**d for j, d in zip(FACES, SHIFTS, strict=True)
            ]
            assert held[n - 1] == records[n - 1][5]
    return dict(
        readings=[list(map(str, row)) for row in records],
        inferred=[list(map(str, row)) for row in data],
        predicted_E=list(map(str, held)),
    )


def run():
    chart, _, _, src = o.rim.fr.sphere_input.build(False)
    raw = o.OUT.read_bytes()
    assert json.loads(raw)["source"] == src
    ports = []
    for k, i, j in [
        (959, 257, 251),
        (928, 234, 251),
        (929, 248, 251),
        (956, 236, 251),
        (957, 232, 257),
    ]:
        assert chart.curl[i][k] == -chart.curl[j][k]
        ports.append([k, i, j, chart.curl[i][k], *chart.seams[k]])
    kernel = kernels(chart)
    return dict(
        source=src,
        optical_control_sha256=sha256(raw).hexdigest(),
        ports=ports,
        inputs=FACES,
        columns=["X", "W", "V", "P_next", "Y_next", "E"],
        gain_ceiling=budgets(kernel),
        trials={
            name: trial(chart, kernel, settings, name == "cut")
            for name, settings in [
                ("three", THREE),
                ("one", ONE),
                ("five", ALL),
                ("cut", THREE),
            ]
        },
        proper_delay=None,
    )


if __name__ == "__main__":
    print(json.dumps(run(), indent=2, allow_nan=False))
