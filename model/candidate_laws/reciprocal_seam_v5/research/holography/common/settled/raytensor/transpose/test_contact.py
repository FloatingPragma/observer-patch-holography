"""An integer calculation on raw seats and a separate count replay."""

import json
from collections import deque
from fractions import Fraction as F

import numpy as np

from . import contact as c

EDGES = ((0, 1), (1, 2), (2, 3), (3, 4), (4, 5), (3, 6), (6, 7))


def route(seq, start):
    current = list(start)
    for link in seq:
        i, j = EDGES[link]
        current[i], current[j] = current[j], current[i]
    return tuple(current)


def test_exchange_count():
    # Raw permutations, with no reliance on amplitudes or the pair compiler.
    start = tuple(range(8))
    want = (6, 7, 5, 4, 3, 2, 0, 1)
    opposite = (7, 6, 4, 5, 2, 3, 1, 0)
    assert route(map(int, c.SWAPS), start) == want
    seen = {start: 0}
    queue = deque([start])
    while queue:
        z = queue.popleft()
        for k in range(7):
            new = route([k], z)
            if new not in seen:
                seen[new] = seen[z] + 1
                queue.append(new)
    assert (
        len(seen) == 40320 and seen[want] == len(c.SWAPS) == 16 and seen[opposite] == 18
    )


def exact(seq):
    # (1,-1,0,...) / sqrt(2) through a list of physical single contacts.
    # Each step multiplies the common denominator by 2. Common field drops out.
    x = [1, -1, 0, 0, 0, 0, 0, 0]
    y = [0] * 8
    for link in seq:
        i, j = EDGES[link]
        a, b, d, e = x[i], y[i], x[j], y[j]
        x = [2 * k for k in x]
        y = [2 * k for k in y]
        x[i], y[i] = a + b + d - e, b - a + d + e
        x[j], y[j] = a - b + d + e, b + a - d + e
    assert x[::2] == [-t for t in x[1::2]]
    assert y[::2] == [-t for t in y[1::2]]
    den = 4 ** len(seq)
    assert sum(a * a + b * b for a, b in zip(x, y, strict=True)) == 2 * den
    return x[::2], y[::2], den


def test_all_fixed_words_exact():
    seen = []
    for code in [*c.phase.codes(), *c.panel.CODES, ()]:
        seq = c.phase.word(code)
        x, y, t = exact(seq)
        a = 2 * sum(x[i] * x[i + 2] + y[i] * y[i + 2] for i in range(2))
        b = 2 * sum(x[i] * y[i + 2] - y[i] * x[i + 2] for i in range(2))
        h = 2 * sum(x[i] ** 2 + y[i] ** 2 for i in range(2)) - t
        d = F(t * t - a * a - b * b - h * h, 2 * t * t)
        z, w, v = exact(seq + c.MIDDLE + seq[::-1])
        assert F(z[0] ** 2 + w[0] ** 2, 2 * v) == d
        seen.append(d)
    assert seen[3:] == [F(1, 2), F(117, 512), F(85, 512), F(109, 512), 0]


def test_replay():
    record = c.run()
    c.experiment.replay(record, json.loads((c.HERE / "counts.json").read_text()))
    for row in record["rows"]:
        for cols in [*row["signs"], row["D"], row["adjoint"]]:
            assert sum(cols) == c.N
        r = row["reader"]
        d = r["predicted_D"]
        v, e = r["D"]
        assert d[0] - e <= v <= d[-1] + e
        x, a = r["adjoint"]
        if row["codes"]:
            assert x + a < d[0]
        rate = r["capped_rate"]
        assert rate[0] <= r["predicted_rate"][1] <= rate[-1]
        z, ez = r["mismatch_stop"]
        assert abs(z - r["predicted_mismatch_stop"][1]) <= ez
    terminal = record["rows"][-1]["cycles"]["stops"][-1]
    assert terminal[0] == c.CAP and terminal[1] == 0 and terminal[3] > 0


def test_cap_and_mismatch_with_a_horizon_atom():
    # Include a word with infinite uncensored mean and sum the survival series.
    d = np.array([0.0, 0.5, 117 / 512, 85 / 512, 109 / 512])
    for h in (1, 3, 512):
        coeff = 1.0
        dwell = np.zeros_like(d)
        for j in range(h):
            dwell += coeff * (1 - d) ** j
            coeff *= (2 * j + 1) / (2 * j + 2)
        result = c.capped(d, h)
        assert abs(result["inverse_duration"] - 1 / dwell.mean()) < 1e-12
        assert abs(result["mismatch"] - (d * dwell).mean()) < 1e-12
        assert (
            abs(result["herald_mark"] - 5 / 8 * d.mean() / (d * dwell).mean()) < 1e-12
        )


def test_local_clocks():
    # None of the finite non-dyadic axial radii need a fitted longitudinal angle.
    from ...skyboost import compare, filters
    from .. import blind_gate

    group = blind_gate.axes()[0]
    seq = c.phase.word(c.panel.CODES[-1])
    target = np.array([7, 7, -7]) / 16
    word = next(
        v for r, v in group.items() if np.all(np.reshape(r, (3, 3)) @ target == -target)
    )
    lookup = c.phase.raw(seq + word)
    v = c.path.BASIS.T @ lookup @ c.path.prepare(0)
    c.CHECK(c.shells.angular(v[None])[0], target)
    p = abs((lookup.T @ c.phase.raw(c.MIDDLE) @ lookup @ c.path.prepare(0))[0]) ** 2
    c.CHECK(p, 109 / 512)
    words = list(filters.survey(False))
    for i, j in enumerate((1, 3, 5)):
        f = words[j]
        assert filters.certify(f)
        k, loss = compare.native(f.code, 2)
        mass = k @ k.conj().T / 2
        probability = mass.trace().real
        c.CHECK(probability + compare.probs(loss, np.eye(2) / 2).sum(), 1)
        c.CHECK(probability, 5 / f.denominator**2)
        rates = []
        for axis in "XYZ":
            a, b = c.path.sky.effects(True, axis)
            rates.append(np.trace((a - b) @ mass).real / probability)
        c.CHECK(rates, np.eye(3)[i] * 0.8)
        c.CHECK((1 - rates[i] ** 2) / 2, 9 / 50)


def test_normalizations():
    # In polar angle, dV=dOmega sin²(t) dt on the upper hemisphere.
    x, w = np.polynomial.legendre.leggauss(24)
    t = (x + 1) * (np.pi / 4)
    s = np.cos(t)
    radius = np.sin(t)
    dV = w * np.pi**2 * radius**2
    uniform = 3 / (4 * np.pi) * s * dV
    d = 0.5 * s * s
    opportunity = uniform / np.sqrt(d)
    stop = uniform * np.sqrt(d)
    a, b = stop.sum(), opportunity.sum()
    c.CHECK(b / a, 8)
    c.CHECK(1 / b, 5 / 8 * (d @ uniform) / a)
    c.CHECK(opportunity / b, dV / np.pi**2)
    c.CHECK(stop / a, 4 * s * s * dV / np.pi**2)
    c.CHECK(opportunity @ radius**2 / b, 0.75)
    c.CHECK(stop @ radius**2 / a, 0.5)
