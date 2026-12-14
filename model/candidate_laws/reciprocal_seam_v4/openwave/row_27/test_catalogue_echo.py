"""Independent binary mark replay, exposure control and panel coverage."""

import json
from itertools import product

import numpy as np

from ...runner import check
from . import catalogue_echo as m


def alternatives(s, appointment, first, second):
    # Rebuild each contact from the calibrated electric diagonal and closed
    # two-word rotation. An unbiased random pi phase duplicates an unread copy.
    gates = []
    detune = np.array(s.fluxes, dtype=float) ** 2
    energy = detune.sum(axis=1) / 108
    for perm in s.swaps:
        x = (energy - energy[perm]) / 2
        g = np.pi / 4
        w = np.hypot(x, g)
        carrier = np.exp(-1j * (energy - x + g))
        stay = carrier * (np.cos(w) - 1j * x * np.sin(w) / w)
        hop = 1j * carrier * g * np.sin(w) / w
        gates.append(np.diag(stay) + np.diag(hop) @ np.eye(6)[perm])
    E, F = (edge[1] for edge in s.edges)
    tag = s.initial[E]
    q = np.array([[word[i] == tag for i in [E, F]] for word in s.words], dtype=float)
    paths = []
    for sign, reply in product(range(first + 1), range(second + 1)):
        v = s.launch()
        out = []
        for n in range(1, appointment + 4):
            v = gates[(n - 1) % 2] @ v
            out.append(abs(v) ** 2 @ q)
            if n == 1 and sign:
                v *= 1 - 2 * q[:, 0]
            if n == appointment and reply:
                v *= 1 - 2 * q[:, 1]
        paths.append(out)
    return np.mean(paths, axis=0)


def test_all_panels():
    result = m.run()
    check(result, json.loads(m.OUT.read_bytes()))
    assert sum(g["count"] for g in result["groups"].values()) == 164592
    assert len(result["panels"]) == 12
    source = json.loads((m.lf.ROOT / "slice202/long_13952.json").read_bytes())
    for key, row in result["panels"].items():
        s, _ = m.lf.setup(source["panels"][key])
        for n in [4, 6]:
            rate = row["appointments"][str(n)]
            out = np.array([alternatives(s, n, *bits) for bits in m.SETTINGS])
            np.testing.assert_allclose(
                out[[0, 2], :n, 1], rate["remote_unmarked_marked"], rtol=0, atol=1e-13
            )
            np.testing.assert_allclose(
                out[:, n:, 0], rate["home_00_01_10_11"], rtol=0, atol=1e-13
            )
            unmarked, marked = rate["remote_unmarked_marked"]
            np.testing.assert_allclose(unmarked[:3], marked[:3], atol=1e-13, rtol=0)
            assert -0.373 < rate["first_leg"] < -0.357
            assert marked[-1] - unmarked[-1] < -0.110
            a, b, c, d = np.asarray(rate["home_00_01_10_11"])
            np.testing.assert_allclose(
                [a[:2], c[:2]], [b[:2], d[:2]], rtol=0, atol=1e-13
            )
            assert d[2] - c[2] > 0.032
            echo = rate["first_return"]
            if n == 4:
                assert -0.157 < echo < -0.124
            else:
                assert 0.231 < echo < 0.265


def test_disjoint_cost_same_return_count():
    data = json.loads(m.OUT.read_bytes())["panels"]
    for k in range(0, 12, 2):
        x, y = [data[f"panel_{j:02d}"] for j in (k, k + 1)]
        assert x["example_A_H_B"] == y["example_A_H_B"]
        assert x["excess_per_sweep"][1] + 0.019 < y["excess_per_sweep"][0]
    # A measurable field-dependent change at fixed first lag for panel 00.
    a, b = [data[f"panel_{j:02d}"]["appointments"]["4"]["first_return"] for j in (0, 1)]
    assert a - b > 0.019
