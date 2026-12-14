"""Resolve the local cost bound and simulate the two-copy sign explicitly."""

import json

import numpy as np

from . import split_cost as m


def record(stem):
    return json.loads(m.OUT.with_name(stem + ".json").read_bytes())


def effect(row):
    a, b, x, y = np.array(row) / m.UNIT
    z = x + 1j * y - (1 + 1j) * (a + b) / 2
    return np.array([[a, z.conjugate()], [z, b]])


def test_end_sign_price_witness():
    saved = record("split_cost")
    assert saved == m.run()
    marker = record("split_mark")
    for name, leak, price in [("N", 0.020, 0.014), ("P", 0.032, 0.004636)]:
        assert saved[name]["loss_lower"] > leak * m.UNIT
        assert abs(saved[name]["price_gain_lower"] / m.UNIT - price) < 1e-12
        g, h, shift, slope, blank, marked, first = np.array(m.SETTINGS[name]) / 10000
        for i, visits in enumerate(marker[name]):
            row = visits[(2 - i) % 4][2]
            E = effect(row[:4]) + float(m.ERR) * np.eye(2)
            T = effect(row[4:]) - float(m.ERR) * np.eye(2)
            assert np.linalg.eigvalsh(E)[-1] < blank
            assert np.linalg.eigvalsh(T)[0] > marked and T[0, 0].real > first
            assert row[4] == saved[name]["odd_first"][i]
            assert (
                np.sqrt((1 - leak) * blank) + np.sqrt(leak * (1 - blank))
            ) ** 2 < marked
            # Extremal dilation. Cost of every omitted direction set to h.
            vals, V = np.linalg.eigh(E)
            B = (V * np.sqrt(vals * (1 - vals))) @ V.conj().T
            end = np.block([[E, B], [B, np.eye(2) - E]])
            assert np.linalg.norm(end @ end - end) < 1e-13
            f = np.diag([0, g, h, h]) + shift * np.eye(4)
            assert np.linalg.eigvalsh(f - slope * end)[0] > 0
            assert np.linalg.eigvalsh(f - 1.05 * slope * end)[0] < 0


def test_same_rates_on_all_inputs_different_outputs():
    saved = record("split_cost")
    swap = np.eye(4)[[0, 2, 1, 3]]
    signs = [(np.eye(4) + s * swap) / 2 for s in (1, -1)]
    singles = np.diag([0, 1])
    total = np.kron(singles, np.eye(2)) + np.kron(np.eye(2), singles)
    for name, gap, limit in [("N", 0.064, 0.00010), ("P", 0.083, 0.00025)]:
        price = (
            record("steady_floor")["duration"]
            if name == "N"
            else record("rim_price")["P_uniform"]
        )
        assert price[1] - price[0] + 800000 < gap * m.UNIT
        for i, info in enumerate(saved[name]["control"]):
            S = effect(record("singlet_cuts")[name]["stops"][i]["split"])
            freq, coin, mix = np.array(info) / m.UNIT
            assert freq + coin < 1 and mix * gap < limit
            _, vecs = np.linalg.eigh(S)
            even = saved[name]["report_even"]
            V = np.kron(np.eye(2), vecs[:, int(even), None])
            actual = np.zeros_like(S)
            for k, proj in enumerate(signs):
                assert np.array_equal(total @ proj, proj @ total)
                if k == int(not even):
                    yes = coin * np.eye(2) + freq * V.conj().T @ proj @ V
                    assert np.linalg.norm(S - yes) < 2e-9
                actual += (
                    freq * V.conj().T @ proj @ np.kron(singles, np.eye(2)) @ proj @ V
                )
            actual += (1 - freq) * singles
            assert abs(actual[0, 0] - mix) < 1e-9
            # An incoherent reference erases the phase dependence.
            assert abs(S[0, 1]) > 0.006
