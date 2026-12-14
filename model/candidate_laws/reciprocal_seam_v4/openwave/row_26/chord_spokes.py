"""Two tagged stations, one local clock on the Level 4 field."""

from fractions import Fraction as F
from itertools import combinations, product
import json
from pathlib import Path

import numpy as np
from scipy.sparse import coo_matrix

from . import word_ranges as w

OUT = Path(__file__).with_suffix(".json")


def returns(chart, pairs):
    # Signed drives, two independent switches, no injected paths or delays.
    edges = [(j, f, s) for j, row in enumerate(chart.sides) for f, s in row]
    i, j, v = zip(*edges, strict=True)
    incidence = coo_matrix((v, (i, j)), shape=(len(chart.seams), chart.faces)).tocsr()
    area = np.array(chart.areas, float)[:, None]
    settings = np.array(list(product((0, 1), (0, 1), (-1, 1))))
    col = np.arange(len(pairs) * 8)
    first, second = np.repeat(np.array(pairs), 8, axis=0).T
    left, right, sign = np.tile(settings, (len(pairs), 1)).T
    q = np.zeros((chart.faces, len(col)))
    p = np.zeros_like(q)
    q[w.CORE] = sign / 10
    records = []
    for _ in range(4):
        p -= incidence.T @ (incidence @ q) / 3
        q += p / (3 * area)
        q[first, col] += left * p[first, col]
        q[second, col] += right * p[second, col]
        records.append(p[w.CORE].copy())
    series = np.array(records).reshape(4, len(pairs), 2, 2, 2)
    signed = (series[..., 1] - series[..., 0]) * 5
    a = signed[:, :, 1, 0] - signed[:, :, 0, 0]
    b = signed[:, :, 0, 1] - signed[:, :, 0, 0]
    both = signed[:, :, 1, 1] - signed[:, :, 0, 0] - a - b
    return np.stack((a, b, both), axis=2)


def read():
    data = w.read()
    assert data == json.loads(w.OUT.read_bytes())
    chart = w.chart()
    pairs = [*combinations(w.RIM, 2), (w.RIM[0], w.CONTROL)]
    results = returns(chart, pairs)
    saved = []
    for pair, signals in zip(pairs, results.transpose(1, 2, 0), strict=True):
        arms = []
        for signal in signals:
            stop = int(np.flatnonzero(np.abs(signal) > 1e-5)[0])
            gain = F(float(signal[stop])).limit_denominator(10**7)
            assert max(abs(signal[:stop]), default=0) < 1e-12
            assert abs(float(gain) - signal[stop]) < 1e-12
            arms.append((stop + 1, gain))
        (i, j), (a, b, c) = pair, arms
        assert a == w.leading(chart, w.CORE, i) and b == w.leading(chart, w.CORE, j)
        edge, amplitude = w.leading(chart, i, j)
        assert (
            2 * c[0] == a[0] + b[0] + edge and c[1] ** 2 == 4 * a[1] * b[1] * amplitude
        )
        saved.append(
            dict(
                faces=list(pair),
                counts=[x[0] for x in arms],
                first=[str(x[1]) for x in arms],
            )
        )
    return dict(
        chart=data["chart"],
        observer=data["owners"][0],
        apertures=dict(zip(map(str, data["aperture"]), data["owners"], strict=True)),
        count_order=["first alone", "second alone", "mixed"],
        pairs=saved[:-1],
        substitution=saved[-1],
        measured_area=None,
        proper_tick=None,
    )


if __name__ == "__main__":
    print(json.dumps(read(), indent=2))
