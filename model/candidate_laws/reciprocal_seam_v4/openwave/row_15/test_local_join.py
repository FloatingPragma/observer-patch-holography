"""Recover the price witness and check it by native contact propagation."""

import json
from pathlib import Path

import numpy as np
from scipy.linalg import expm

from . import local_join as j

DATA = json.loads(Path(j.__file__).with_suffix(".json").read_bytes())


def test_record():
    j.verify(j.read(), DATA)
    assert DATA["unit"] == 10**8
    assert DATA["priorities"] == [44, 45, 47, 23, 21]
    a, b = DATA["plus"], DATA["minus"]
    assert abs(sum(a["stationary"]) - j.UNIT) <= 45
    assert a["stationary"] == b["stationary"]
    for name in ("joined", "isolated"):
        assert a[name][:4] == b[name][:4]
    assert 8 * (a["isolated_price_yes"] - b["isolated_price_yes"]) / j.UNIT > 0.07812
    assert (b["joined"][4]["odd"][3] - a["joined"][4]["odd"][3]) / j.UNIT > 0.0485
    assert (b["joined"][5]["lower"][1] - a["joined"][5]["lower"][1]) / j.UNIT > 0.0165
    # Within each parity the separation of the first and last lines
    # demands a nonconstant price regardless of whole turns or stock offset.
    q = np.array(DATA["local_prices"]) / j.UNIT
    assert 2.35 < q[4] - q[0] < np.pi
    assert 0.0059 * 2.35 / 6 > 0.0023


def test_contacts():
    s, a, v, words = j.setup()
    price, q, steps, wait, cols = j.controls(s, a, v)
    matrix, m = j.span(s, v, words, steps)
    x, y = j.witness(matrix, price)
    assert np.allclose(
        expm(-1j * price), v.T @ wait @ steps[1] @ steps[0] @ v, rtol=0, atol=1e-12
    )
    assert np.max(abs(np.diag(m.conj().T @ v @ (x - y) @ v.T @ m))) < 1e-10
    # Instead of measuring the isolated price directly, measure the
    # stationary label of each half. Independently propagate the mixtures.
    labels = np.kron(cols, cols)
    tilted = np.ravel(q[:, None] + q)
    for name, rho in (("plus", x), ("minus", y)):
        p = np.diag(labels.conj().T @ rho @ labels).real
        assert abs(p @ tilted / 8 - DATA[name]["isolated_price_yes"] / j.UNIT) < 1e-8
        assert np.all(p >= -1e-10) and abs(p.sum() - 1) < 1e-10
        val, eig = np.linalg.eigh(rho)
        assert val.min() > -1e-12
        live = v @ (eig * np.sqrt(np.maximum(val, 0.0)))
        for t in range(6):
            got = DATA[name]["joined"][t]
            pred = np.sum(abs(live) ** 2, axis=1) @ (np.array(s.words) == 5)
            odd = [np.linalg.norm(live - live[moved]) ** 2 / 4 for moved in s.swaps]
            np.testing.assert_allclose(
                pred, np.array(got["lower"]) / j.UNIT, atol=1e-8, rtol=0
            )
            np.testing.assert_allclose(
                odd, np.array(got["odd"]) / j.UNIT, atol=1e-8, rtol=0
            )
            h = np.diag(s.electric)
            for link in s.layers[t % 3]:
                h += np.pi / 4 * (np.eye(90) - np.eye(90)[s.swaps[link]])
            live = expm(-1j * h) @ live
    # Verify equality even for complete blocks within each outer record.
    same = (words[:, None, [0, 5]] == words[None, :, [0, 5]]).all(axis=2)
    diff = v @ (x - y) @ v.T
    for t in range(4):
        all_words = np.array(s.words)
        equal = (all_words[:, None, [0, 5]] == all_words[None, :, [0, 5]]).all(axis=2)
        assert abs(diff[equal]).max() < 1e-11
        if t < 3:
            diff = steps[t] @ diff @ steps[t].conj().T
    assert same.sum() == 144


def test_neutral_constant():
    # Construct the price direction that really transfers. Exchange any two
    # neutral ranks, including two uppers or two vacancies on the same word.
    s, a, v, _ = j.setup()
    total = np.zeros((90, 90))
    for i, word in enumerate(s.words):
        neutral = [k for k, label in enumerate(word) if label != 5]
        for k in neutral:
            for other in neutral:
                if k >= other:
                    continue
                y = list(word)
                y[k], y[other] = y[other], y[k]
                total[s.words.index(tuple(y)), i] += 1
    for group in s.layers:
        h = s._generator(group)
        np.testing.assert_allclose(h @ total, total @ h, atol=1e-14, rtol=0)
    parity = np.eye(6)[
        [a.words.index(tuple({0: 4, 4: 0, 5: 5}[z] for z in word)) for word in a.words]
    ]
    np.testing.assert_array_equal(
        v.T @ total @ v,
        np.kron(parity, np.eye(6)) + np.kron(np.eye(6), parity) + 2 * np.eye(36),
    )
