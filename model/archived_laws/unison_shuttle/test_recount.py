"""Recount both pulse arms on the high ends. Check adjoints by forward derivatives."""

import json
import numpy as np

from ..chime import sphere
from ..unison_loom import balance
from . import records, response


def forward(start, pair, order):
    """High-side mean and its sensitivity to a unit spare at each high end."""
    m = len(pair)
    x = np.zeros((len(start), 1 + m))
    x[:, 0] = start
    gains = np.empty((m, 1 + m))
    for e in order:
        low, high = pair[e]
        gain = (x[low] - x[high]) / 2
        gain[e + 1] += 1
        gains[e] = gain
        x[low] -= gain
        x[high] += gain
    return gains


def recount(info, tape, work):
    d, _ = balance.design(info)
    pulse = balance.loops(info, d).sum(1)
    pair = np.stack([d.argmax(0), d.argmin(0)], axis=1)
    n = len(d)
    words = sphere._codes(info).reshape(n, -1, 3).astype(int)
    start = words[:, 0, -1] // 3 % 3
    ballots = info["ballots"]
    order = sorted(
        range(len(pair)),
        key=lambda e: sorted((ballots[i] for i in pair[e]), reverse=True),
        reverse=True,
    )
    low, high = pair.T
    delta = start[low] - start[high]
    score = delta * tape["close"][0] - abs(delta) / 2
    ranked = sorted(order, key=score.__getitem__, reverse=True)
    orders = [order, ranked]
    actual = np.empty(len(pair), int)
    visits = tape["lab"][1].tolist()
    for e, (i, j) in enumerate(pair):
        word = words[j, 1, visits[j].index(i)]
        actual[e] = word // 3 % 3 - word // 27
    end = start - d @ actual
    np.testing.assert_array_equal(end, words[:, 1, -1] // 3 % 3)
    sweeps = [forward(start, pair, o) for o in orders]
    w = sweeps[1][:, 0] - sweeps[0][:, 0]
    for o, g in zip(orders, sweeps):
        levels = response.layers(pair, np.argsort(o)[None, :], n)
        mean = response.forecast(pair, levels, start[None, :])
        np.testing.assert_array_equal(mean[0], -g[:, 0])
        test = response.price(
            pair, levels, start[None, :], -actual[None, :], mean, -w[None, :]
        )
        # Compose each forward impulse with the final signed score.
        scaled = np.outer(response.LAM, w @ g[:, 1:] / 2)
        cost = (np.logaddexp(scaled, -scaled) - np.log(2)).sum(1)
        log = np.outer([1.0, -1.0], response.LAM) * (w @ (actual - g[:, 0])) - cost
        np.testing.assert_allclose(test["capitals"], log, atol=1e-10)
    opened = (tape["lo"][1] + tape["hi"][1]) / 2
    return pulse, opened, actual, sweeps[work][:, 0], end


def test_paired_recount():
    result = json.loads((records.HERE / "response.json").read_bytes())
    rows = {}
    for key, info, tape in records.cases():
        name, setting = key.rsplit("/", 1)
        if setting != "quiet":
            rows[name, setting] = recount(info, tape, int(key.startswith("shuttle/")))
    assert len(rows) == 32 and len(result["pulse"]) == 16
    for name, row in result["pulse"].items():
        p, x, a, u, y = rows[name, "plus"]
        q, z, b, v, r = rows[name, "minus"]
        np.testing.assert_array_equal(p, q)
        np.testing.assert_allclose(x - z, 2 * p, rtol=0, atol=1e-12)
        np.testing.assert_allclose(
            [p @ x, p @ z] / (p @ p), [row["read_plus"], row["read_minus"]]
        )
        assert row["gain"] == p @ (a - b)
        assert row["predicted"] == p @ (u - v)
        assert row["changed_homes"] == np.count_nonzero(y - r)
        assert row["changed_edges"] == np.count_nonzero(a - b)
