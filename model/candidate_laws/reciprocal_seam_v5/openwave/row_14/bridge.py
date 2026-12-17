"""Measure the loss to other lines when the two selected preparations meet."""

import json
from pathlib import Path

import numpy as np

from . import uniform as u

HERE = Path(__file__).parent
ARMS = ("N", "P")
ERROR = 1e-4


def infer(pair, switch, amplitude, err=0.0):
    # Use only the N sharp measurements to calibrate this common contact.
    h_hi = (switch[0] + err) / (pair[0] - err)
    assert 0 < h_hi < 1 and min(switch) > err
    direct_max = (amplitude + np.sqrt(2) * err) ** 2 / (1 - h_hi)
    return direct_max, direct_max / (switch - err)


def line_cost(g, companion, x):
    keep = np.repeat(g.data[0][:, 9] == companion, 5)
    steps = [
        (g.layer(k)[keep][:, keep], g.generator(k)[keep][:, keep])
        for k in u.split_cost.LAYERS
    ]
    a, b, c, d = [gate for gate, _ in steps]
    v = u.bounds(d @ c @ b @ a)
    weights = abs(x[keep].conj() @ v) ** 2
    price = np.zeros(len(v))
    for gate, h in steps:
        price += (v.conj() * (h @ v)).sum(0).real
        v = gate @ v
    return weights @ price, weights[price.argmin()]


def report():
    reg = u.chart()
    u.profile.register(dict(reg, active=list(map(list, u.split_cost.LAYERS))))
    g = u.profile.source.guide(False)
    u.embedding(g)
    ref = json.loads((HERE / "profile.json").read_bytes())
    selected = json.loads((HERE / "selector.json").read_bytes())
    unit = selected["unit"]
    assert selected["manifest"] == ref["manifest"] == reg["manifest"]
    x = []
    for label, j in zip(ARMS, (4, 5), strict=True):
        price, phase = ref[label]["duration_and_phase"]
        assert abs(price / ref["unit"] - selected[label]["target"][0] / unit) < 1e-7
        x.append(
            u.profile.line(g, {"unit": ref["unit"], label: {"phase": phase}}, label, j)[
                0
            ]
        )
    a, b, c, d = [g.layer(k) for k in u.split_cost.LAYERS]
    first = b @ (a @ np.column_stack(x))
    e7, e8 = np.repeat(g.data[3][:, 7:9], 5, axis=0).T
    assert np.all(first[e8 != 0, 0] == 0) and np.all(first[e8 != 3, 1] == 0)
    pair = (abs(first[e7 == 3]) ** 2).sum(0)
    opened = g.layer(tuple(reg["layers"][2])) @ first
    control = c @ first
    switched = np.column_stack([opened[:, 0] * (e8 == 3), opened[:, 1] * (e8 == 0)])
    switch = (abs(switched) ** 2).sum(0)
    h = switch[0] / pair[0]
    assert abs(switch[1] - h * pair[1]) < 1e-12

    def fringe(state):
        l, r = state[e8 == 3].T
        rates = np.array(
            [np.vdot(l + z * r, l + z * r).real / 2 for z in (1, -1, 1j, -1j)]
        )
        return np.hypot(*(rates[::2] - rates[1::2])) / 2

    amp = fringe(opened)
    assert fringe(control) < 1e-12
    on_line, fraction = infer(pair, switch, amp)
    cap, upper = infer(pair, switch, amp, ERROR)
    # Continue to a sweep boundary and park the companion again.
    physical = d @ switched
    target = d @ control[:, ::-1]
    direct = abs((target.conj() * physical).sum(0)) ** 2
    np.testing.assert_allclose(direct, on_line, atol=1e-12, rtol=0)
    values = []
    for i, companion in enumerate((5, 4)):
        value, prob = line_cost(g, companion, physical[:, i] / np.sqrt(switch[i]))
        assert abs(prob - fraction[i]) < 1e-9
        values.append(value)
    floor = np.array([selected[arm]["target"][0] for arm in ARMS]) / unit
    second = np.array([selected[arm]["next_price"] for arm in ARMS]) / unit
    minimum = second[::-1] - upper * (second - floor)[::-1] - 0.0011
    return {
        "manifest": reg["manifest"],
        "homes": reg["holders"],
        "unit": u.UNIT,
        "order": ["N to P", "P to N"],
        "pair": u.record(pair),
        "switch": u.record(switch),
        "fringe": u.record(amp),
        "contact_h": u.record(h),
        "direct": u.record(on_line),
        "direct_cap": int(np.ceil(cap * u.UNIT)),
        "fraction": u.record(fraction),
        "fraction_cap": np.ceil(upper * u.UNIT).astype(int).tolist(),
        "floor_after_change": np.floor(minimum * u.UNIT).astype(int).tolist(),
        "delayed_after_change": u.record(np.array(values)),
    }


if __name__ == "__main__":
    print(json.dumps(report(), indent=2))
