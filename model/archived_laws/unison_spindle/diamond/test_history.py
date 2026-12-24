"""Check the longest terminal series with the opposite endpoint and an SVD."""

import json

import numpy as np
import pytest

from .. import clock_trial
from ..regular_ball import audit_work
from ..wall_balance import power
from . import history, records as r


def test_terminal_series():
    base = power.HERE / "fresh" / "spindle"
    key = history.FOCUS[0]
    book = power.manifest(base, power.FRESH)
    info, tape, _ = clock_trial.read(base, key, book[key])
    gain, k, P, V, _, G, *_ = audit_work.channels(info, tape)
    m = r.kg.layout(info)
    high = (
        r.sphere._codes(info)
        .reshape(m.n, -1, 3)
        .astype(int)[m.pair[:, 1], :, m.slot[:, 1]]
        .T
    )
    last = m.slot.sum(1) == 4
    delta = (high % 3 - high // 3 % 3) * last
    t = 1 + np.flatnonzero((delta[1:-1] != 0).any(1))
    e = delta[t] @ P
    C, orient = r.kg.oriented(info)
    angle = -r.kg.H * (delta[t] @ C) * orient
    a, b, c, d = np.moveaxis(tape["rate"][t + 1], -1, 0)
    z = (
        2 * (a * np.sin(angle / 3) + b * np.cos(angle / 3))
        - 3 * (d * np.cos(angle / 2) - c * np.sin(angle / 2))
    ) / 5
    other = (z * orient) @ V
    v, _, (_, q, _, B, _, W, S) = r.drive.scales(r.kg.instrument(info))
    L = r.kg.H * B / v
    opening = (tape["lo"][t] + tape["hi"][t]) / 2
    midpoint = (opening + gain[t]) @ P - e / 2
    signal = tape["close"][t] @ P
    expected = json.loads((r.HERE / "history.json").read_bytes())["focus"][key]
    assert len(t) == expected["cuts"]
    assert 2 * expected["corrected"]["lower"] > 823 * expected["corrected"]["capacity"]
    full = history.bounds(history.read(info, tape), history.PRIMARY)
    for name, s in (("ordinary", 1 / 3), ("corrected", 1)):
        factor = (q * q * W + s * S - 1) / B**2
        grad = e * (factor + W * (L * r.kg.H / 2) ** 2)
        direction = (midpoint * grad).sum(1) / (grad**2).sum(1)
        a = L * (r.kg.H * signal / 2 - G[t + 1] / k)
        b = L * (r.kg.H * (signal - e) / 2 - other / k)
        gap = ((2 * signal - e) * e * factor + W * (a + b) * (a - b)).sum(1) / 2
        assert direction @ gap == pytest.approx(expected[name]["actual"], abs=1.0e-7)
        assert full[name] == pytest.approx(expected[name], rel=1.0e-7, abs=1.0e-8)
