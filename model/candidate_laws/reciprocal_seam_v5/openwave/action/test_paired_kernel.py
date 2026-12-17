"""Check the one-tag subtraction, hidden charge price and sharp prediction."""

import json
from math import exp

import numpy as np
import pytest
from flint import acb, arb, ctx
from scipy.linalg import expm

from . import paired_kernel as m


def test_inventory_and_terminal_rates():
    data = json.loads(m.OUT.read_bytes())
    replay = m.report()
    assert data["manifest"] == replay["manifest"] == m.strict_price.PIN
    assert data["homes"] == replay["homes"] and data["depths"] == [7, 6, 19]
    assert data["parked"] == json.loads(json.dumps(m.BRANCHES))
    assert data["cap"] == m.CAP == 50
    for code in m.CODES:
        arm = data["arms"][code]
        state, sector, parked = m.setup(code)
        assert arm["parked"] == list(map(list, parked))
        assert arm["fields"] == list(sector.fluxes[0])
        # Balance every home, including held vertices, from the leaves up.
        local = dict(
            zip(m.LINE, map(m.dynamics.Q.__getitem__, sector.initial), strict=True)
        )
        for arm_edges, labels in zip(m.BRANCHES, parked, strict=True):
            for (_, child), label in zip(arm_edges, labels, strict=True):
                local[child] = m.dynamics.Q[label]
            for parent, child in reversed(arm_edges):
                local[parent] += local.pop(child)
        assert np.array_equal(
            np.cumsum(list(local.values())), [arm["fields"][k] for k in (1, 0, 2)] + [0]
        )
        np.testing.assert_allclose(
            arm["bins"], replay["arms"][code]["bins"], atol=2e-12, rtol=0
        )
        result = m.dynamics.distribution(m.dynamics.release(state, m.EDGES, 4))
        bins = np.zeros(3)
        for (w, _), v in result.items():
            bins[(w[0] != 1) + (w[3] != 1)] += v
        np.testing.assert_allclose(bins, arm["bins"][0], atol=1e-13, rtol=0)
    for lower, tag in (("51", "21"), ("15", "12")):
        np.testing.assert_allclose(
            replay["arms"][lower]["bins"],
            replay["arms"][tag]["bins"],
            atol=1e-13,
            rtol=0,
        )
    for code, expected in (("22", 1.25), ("52", 1.375), ("25", 1.375)):
        h4 = np.array(replay["arms"][code]["bins"][2]) @ [0, 1, 2]
        assert h4 == pytest.approx(expected, abs=1e-13, rel=0)
    for row, bank in zip(replay["scales"], data["scales"], strict=True):
        assert row == pytest.approx(bank, abs=2e-12, rel=0)
        assert abs(row["forecast"] - row["held"]) <= 2 * row["continue"] ** 50 + 1e-12
        assert abs(row["electric"] - row["held"]) < 1e-7
        assert abs(row["skip_idle"] - row["held"]) > 0.080
    np.testing.assert_allclose(replay["kernel"], data["kernel"], atol=2e-12, rtol=0)


def test_symmetric_and_exterior_square_generators():
    # Intertwine both generators, rather than just the sampled powers.
    single, mix, equal, charged = [m.setup(c)[1] for c in ("51", "52", "22", "55")]
    pair = np.zeros((12, 6))
    anti = np.zeros((16, 6))
    sign = []
    for r, w in enumerate(mix.words):
        i, j = w.index(5), w.index(2)
        k = equal.words.index(tuple(2 if t == 5 else t for t in w))
        pair[r, k] = 1
        sign.append(1 if i < j else -1)
        if i < j:
            anti[4 * i + j, k], anti[4 * j + i, k] = 1, -1
    odd = pair * np.array(sign)[:, None]
    order = np.argsort([w.index(5) for w in single.words])
    assert [tuple(5 if i == 2 else i for i in w) for w in equal.words] == list(
        charged.words
    )
    extra = np.diag([16 / 108 if w[0] == w[1] else 0 for w in charged.words])
    for layer in single.layers:

        def h(sec, layer=layer):
            return sec._generator(layer) - sec.electric[0] * np.eye(len(sec.words))

        a = h(single)[np.ix_(order, order)]
        wedge = np.kron(a, np.eye(4)) + np.kron(np.eye(4), a)
        np.testing.assert_allclose(h(mix) @ pair, pair @ h(equal), atol=1e-14, rtol=0)
        np.testing.assert_allclose(
            h(mix) @ odd, odd @ (anti.T @ wedge @ anti) / 2, atol=1e-14, rtol=0
        )
        np.testing.assert_allclose(h(charged) - h(equal), extra, atol=1e-14, rtol=0)
    # Dropping the idle excess preserves both first end distributions.
    centre, wings = (charged._generator(layer) for layer in charged.layers)
    v = expm(-1j * (wings - extra)) @ expm(-1j * centre)
    for n in (1, 2):
        np.testing.assert_allclose(
            abs(np.linalg.matrix_power(v, n)[:, 0]) ** 2,
            abs(charged.evolve(2 * n)) ** 2,
            atol=1e-13,
            rtol=0,
        )


def test_sign_and_late_forecast_with_detector_errors():
    data = json.loads(m.OUT.read_bytes())
    c, r, blank = m.scores(data["arms"])
    np.testing.assert_allclose(r, blank, atol=2e-12, rtol=0)
    assert 82 * exp(-(2**30) * 0.0002**2 / 2) < 1e-6
    with ctx.workprec(128):
        # Enclose each reported score including 1e-10 for displayed values.
        width = arb(".0002000001")
        charged = [arb(a, width) for a in c]
        ref = [arb(a, 4 * width) for a in r]
        p = 2 * arb(data["arms"]["55"]["bins"][0][1], width)
        u, m3, j4 = -charged[0], charged[1], charged[2]
        v = -(1 - p - u * u).sqrt()
        real = (p * (u * u - v * v - j4) - u * (p * p - 2 * m3 * m3)) / (2 * v * m3)
        a, b = acb(u, v), acb(real, m3)
        kernel = a, b, -a.conjugate() * b / p
        for i, scale in enumerate(data["scales"], 3):
            z = arb(str(scale["continue"]))
            tail = arb(0, 2 * z**50)
            delta = m.inverse(z, charged, charged[i] + tail) - m.inverse(
                z, ref, ref[i] + tail
            )
            assert delta > 0.006 if i == 3 else delta < -0.30
            assert abs(m.predict(kernel, acb(z)) - charged[i] + tail) < 0.016
