"""Unconditional polarization signs from native generators and separable GH launches."""

from itertools import product
import json

import numpy as np
from scipy.linalg import expm

from . import exchange_form as e
from . import spot_metric as m
from ...dynamics import Sector


def lottery():
    # A ray at each end. Both choices of label are uniform in the shared basis.
    i, j = np.indices((3, 3))
    bases = [np.eye(3)] + [
        np.exp(2j * np.pi * (i * j + k * j * j) / 3) / np.sqrt(3) for k in range(3)
    ]
    names = [(a, b) for basis in bases for a, b in product(basis, repeat=2)]
    psi = np.array([np.kron(a, b) for a, b in names])
    odd = np.array(
        [np.linalg.norm(z.reshape(3, 3) - z.reshape(3, 3).T) ** 2 / 4 for z in psi]
    )
    p = np.array([1 / 6, 1 / 3, 1 / 2])
    weights = np.where(odd < 1e-12, (1 - 2 * p[:, None]) / 12, 2 * p[:, None] / 24)
    assert weights.min() >= 0
    np.testing.assert_allclose(weights.sum(1), 1, atol=1e-14, rtol=0)
    np.testing.assert_allclose(weights @ odd, p, atol=1e-14, rtol=0)
    return psi, weights


def terminal_forms():
    # All sites have charge +1 in thirds. Blank, signal and reference are 1,2,3.
    edges = [tuple(map(m.sid, pair)) for pair in m.PAIRS]
    flux = (3, 4, -1, -1, 6, 8, -1, 1)
    names = []
    blocks = []
    for size in range(1, 4):
        for k in range(size + 1):
            labels = [2] * k + [3] * (size - k) + [1] * (9 - size)
            sector = Sector(edges, dict(zip(m.IDS, labels, strict=True)), flux)
            assert dict(zip(sector.owners, sector.exterior, strict=True)) == {
                key: 9 if key == m.sid("H") else 0 for key in m.IDS
            }
            assert (
                tuple(tuple(m.PAIRS[i] for i in layer) for layer in sector.layers)
                == m.LAYERS
            )
            gates = [expm(-1j * sector._generator(layer)) for layer in sector.layers]
            blocks.append((slice(len(names), len(names) + len(sector.words)), gates))
            order = [sector.owners.index(key) for key in m.IDS]
            names.extend(tuple(w[j] for j in order) for w in sector.words)
    rows = {w: i for i, w in enumerate(names)}
    amp = np.zeros((len(names), 5, 9), complex)
    for col, site in enumerate(m.INDEX):
        for gh, (g, h) in enumerate(product((1, 2, 3), repeat=2)):
            for colour in (2, 3):
                word = [1] * 9
                word[site], word[6], word[7] = colour, g, h
                amp[rows[tuple(word)], col, gh] = 1 / np.sqrt(2)
    psi, weights = lottery()
    for stop in range(2, 15):
        for block, gates in blocks:
            v = amp[block]
            v[:] = (gates[(stop - 1) % 5] @ v.reshape(len(v), -1)).reshape(v.shape)
        # Recombine the conserved inventories before computing local signs.
        trials = amp @ psi.T
        np.testing.assert_allclose(
            np.sum(abs(trials) ** 2, axis=0), 1, atol=2e-14, rtol=0
        )
        if stop == 4:
            # A separate, destructive exchange-sign test just after the first DG.
            swap = [rows[w[:6] + (w[7], w[6], w[8])] for w in names]
            odd = (trials - trials[swap]) / 2
            rates = np.einsum(
                "nik,njk,pk->pij", odd.conj(), odd, weights, optimize=True
            )
            expected = np.array([1 / 4, 1 / 3, 5 / 12])[:, None, None] * np.eye(5)
            np.testing.assert_allclose(rates, expected, atol=2e-14, rtol=0)
        panels = []
        for site in range(9):
            a = [i for w, i in rows.items() if w[site] == 2]
            b = [rows[names[i][:site] + (3,) + names[i][site + 1 :]] for i in a]
            forms = []
            for sign in (1, -1):
                v = (trials[a] + sign * trials[b]) / np.sqrt(2)
                forms.append(
                    np.einsum("nik,njk,pk->pij", v.conj(), v, weights, optimize=True)
                )
            panels.append(forms[0] - forms[1])
        yield stop, np.array(panels)


def test_native_lottery_and_support():
    data = json.loads(e.OUT.read_text())
    assert data == e.report()
    assert data["manifest_sha256"] == m.reg.DIGEST
    # Compare each complex coefficient, even where signs cancel in the pooled sum.
    for stop, panels in terminal_forms():
        slopes = 3 * (panels[:, 2] - panels[:, 0])
        if stop <= 8:
            np.testing.assert_allclose(slopes[6:].sum(0), 0, atol=2e-14, rtol=0)
            np.testing.assert_allclose(slopes[:6], 0, atol=2e-14, rtol=0)
        if stop < 8:
            continue
        for i, site in enumerate(m.NAMES):
            k, h = e.record()[stop][site]
            predicted = np.array(
                [
                    np.array(k, complex) + p * np.array(h, complex)
                    for p in (1 / 6, 1 / 3, 1 / 2)
                ]
            )
            np.testing.assert_allclose(panels[i], predicted, rtol=0, atol=2e-14)
        if stop == 12:
            cd = panels[2:4].sum(0)
            slope = 3 * (cd[2] - cd[0])
            np.testing.assert_allclose(
                slope, -3 * (panels[6:, 2] - panels[6:, 0]).sum(0), atol=5e-14, rtol=0
            )
            for field, observed in (
                ("initial", cd[1] - slope / 3),
                ("derivative", slope),
            ):
                encoded = data[field]
                form = (
                    np.array(encoded["real"]) + 1j * np.array(encoded["imag"])
                ) / data["denominator"]
                np.testing.assert_allclose(observed, form, atol=5e-14, rtol=0)
            check_quadratures(-slope)


def check_quadratures(loss):
    # Quiet pilot rows in a common launch convention. Compare both signs of i.
    w = np.array([m.neutral(1, n)[i, m.INDEX] for n, i in ((2, 3), (6, 2))])
    np.testing.assert_allclose(w, np.array(e.PILOT, complex), atol=1e-15, rtol=0)
    settings = np.array([[1, 0], [0, 1], [1, 1], [1, -1], [1, 1j], [1, -1j]], complex)
    launches = settings @ w.conj()
    launches /= np.linalg.norm(launches, axis=1, keepdims=True)
    scores = 256 * np.einsum("bi,ij,bj->b", launches.conj(), loss, launches)
    np.testing.assert_allclose(
        scores, [13, 20, 47 / 2, 19 / 2, 35 / 2, 31 / 2], atol=5e-12, rtol=0
    )
    np.testing.assert_allclose(
        loss @ (np.eye(5) - w.conj().T @ w), 0, atol=5e-14, rtol=0
    )
