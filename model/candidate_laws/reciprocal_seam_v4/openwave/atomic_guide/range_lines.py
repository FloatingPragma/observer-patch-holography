"""Test a held unit source and a mobile opposite single on the same calibrated guide."""

from hashlib import sha256
from itertools import combinations
import json
from math import pi
from pathlib import Path

import numpy as np

from ...dynamics import CHARGE_THIRDS, Sector

OUT = Path(__file__).with_suffix(".json")
BASE = OUT.parent.parent / "slice202"
GUIDE = BASE / "guide.json"
MANIFEST = BASE / "receipts/level202-r13952/manifest.json"
START = 1025
WIDTHS = [1, 2, 4, 8, 16]
GUIDE_SHA = "03da570cecff0870e8c4b8ed02ee70b4f415cac409acfd4016a63592fd3b1ac3"


def chart():
    assert sha256(GUIDE.read_bytes()).hexdigest() == GUIDE_SHA
    data = json.loads(GUIDE.read_text())
    assert sha256(MANIFEST.read_bytes()).hexdigest() == data["manifest_sha256"]
    return data


def contact(a, b, label, bias):
    model = Sector([(a, b)], {a: label, b: 0}, [bias])
    v = model.evolve(1)
    p = float(abs(v[1]) ** 2)
    o = float(abs(v[1] - v[0]) ** 2 / 2)
    jump = model.fluxes[1][0] - bias
    assert jump == -CHARGE_THIRDS[label]
    return dict(p=p, odd=o, jump=jump, price=pi / 4 * (1 - 2 * o) / p)


def work(data, bias):
    path = data["source_offsets"][START - 1 : START + 17]
    # Separate neutral timing copies use two equal-price visits per relay.
    increments = []
    for a, b in zip(path[1:-1], path[2:], strict=True):
        increments.append(contact(a, b, 5, bias)["price"])
    for a, b in zip(path[:-1], path[1:], strict=True):
        for x, y in [(a, b), (b, a)]:
            s = Sector([(x, y)], {x: 4, y: 0}, [bias if x == a else -bias])
            assert abs(abs(s.evolve(2)[1]) ** 2 - 1) < 1e-13
    bill = np.cumsum(increments)
    return dict(
        bias=bias,
        first=contact(*path[1:3], 5, bias),
        neutral=contact(*path[1:3], 4, bias),
        extra=[float(bill[n - 1]) for n in WIDTHS],
    )


def guide(data, n, tag):
    path = data["source_offsets"][START : START + n]
    ranks = data["priorities"][START : START + n - 1]
    edges = [(path[i], path[i + 1]) for i in np.argsort(ranks)]
    s = Sector(edges, {x: (tag if x == path[0] else 0) for x in path}, [0] * (n - 1))
    assert len(s.words) == n
    assert all(
        q == (CHARGE_THIRDS[tag] if k == path[0] else 0)
        for k, q in zip(s.owners, s.exterior, strict=True)
    )
    return s


def decode(m):
    # The columns are the first n images of the same prepared vector.
    n = len(m) - 1

    def moment(k):
        return m[k] if k >= 0 else m[-k].conjugate()

    def matrix(lag):
        return np.array([[moment(j - i + lag) for j in range(n)] for i in range(n)])

    gram = matrix(0)
    shift = matrix(1)
    transfer = np.linalg.solve(gram, shift)
    phases = np.sort(-np.angle(np.linalg.eigvals(transfer)))
    return gram, transfer, phases


def defect(phases):
    n = len(phases)
    # Any three visible lines, either phase orientation and every possible origin of one zone.
    return min(
        abs((z[k] - z[j]) - 5 / 27 * (z[j] - z[i]))
        for order in (phases, -phases[::-1])
        for z in [np.r_[order, order + 2 * pi]]
        for i in range(n)
        for j, k in combinations(range(i + 1, i + n), 2)
    )


def spectrum(data, n, tag):
    s = guide(data, n, tag)
    period = len(s.layers)
    m = [s.evolve(k * period)[0] for k in range(n + 1)]
    gram, transfer, z = decode(m)
    prediction = (gram @ np.linalg.matrix_power(transfer, 2 * n + 1))[0, 0]
    held = s.evolve((2 * n + 1) * period)[0]
    assert abs(held - prediction) < 1e-10

    def rates(w):
        return [float((1 + v) / 2) for v in (w.real, w.imag)]

    return dict(
        places=n,
        label=tag,
        period=period,
        calibration=[rates(w) for w in m],
        gram_min=float(np.linalg.eigvalsh(gram).min()),
        phases=z.tolist(),
        minimum_error=float(defect(z)),
        held_stop=2 * n + 1,
        predicted_return=float(abs(prediction) ** 2),
        direct_return=float(abs(held) ** 2),
    )


def report():
    data = chart()
    return dict(
        manifest=data["manifest_sha256"],
        guide=GUIDE_SHA,
        holders=data["source_offsets"][START - 3 : START + 17],
        distances=[1 + n for n in WIDTHS],
        echo_counts=[4 * (1 + n) for n in WIDTHS],
        experiments=[work(data, h) for h in (0, -1, 1)],
        spectroscopy=[spectrum(data, n, j) for n, j in ((4, 5), (6, 5), (4, 4))],
    )


if __name__ == "__main__":
    OUT.write_text(json.dumps(report(), indent=2) + "\n")
