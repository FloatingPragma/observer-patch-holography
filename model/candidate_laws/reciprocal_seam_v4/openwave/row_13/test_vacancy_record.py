"""Read the incident swap sign, then compare an explicit finite position meter."""

import json
from math import cos, pi

import numpy as np

from . import free_pair_gap as lines, matched_receiver as m

G = pi / 4
LENGTH = 157
C = cos(pi / (LENGTH + 1))


def test_material_price():
    # Nominal minima over the two lines at each of the four offsets.
    minima = {
        "N": [0.23009815, 0.34964224, 0.33425838, 0.12379232],
        "P": [0.28775042, 0.34098731, 0.28581208, 0.17263606],
    }
    for side, src in [("N", lines.N_PHASE), ("P", lines.P_PHASE)]:
        data, y = lines.lines(side, json.loads(src.read_bytes()))
        guide = m.c.Positive(data)
        vac = np.repeat((data[0] == 0).argmax(axis=1), 5)
        assert np.all((data[0] == 0).sum(1) == 1)
        x = start = y.reshape(-1, 2)
        for layer, floor in zip(m.s.LAYERS, minima[side], strict=True):
            # Hit for even, miss for odd, fair coin for an idle vacancy.
            z = x @ m.s.probes()
            p = m.prob(z) / 2
            for k in layer:
                assert np.any((data[0][:, k : k + 2] == [0, 4]).all(axis=1))
                ids = (vac == k) | (vac == k + 1)
                moved = guide.gates[k][0] @ z
                p += m.prob((z + moved)[ids] / 2) - m.prob(z[ids]) / 2
            a, b, u, v = G * (2 * p - 1)
            off = u - (a + b) / 2 + 1j * ((a + b) / 2 - v)
            measured = np.array([[a, off], [off.conjugate(), b]])
            # Independent unread copy on all ten positions and the full price.
            h = guide.generator(layer)
            charge = -x.conj().T @ (h @ x)
            for j in range(10):
                part = x * (vac == j)[:, None]
                charge += part.conj().T @ (h @ part)
            assert np.max(abs(measured - charge)) < 1e-10
            assert abs(np.linalg.eigvalsh(charge)[0] - floor) < 1e-7
            x = guide.layer(layer) @ x
        assert np.linalg.norm(x - start * np.diag(start.conj().T @ x)) < 1e-10
        err = 4 * (2 * G * 1e-5 + 1e-7) + (1 - C) / 6 + 1e-7
        assert min(minima[side]) - err > (0.1236 if side == "N" else 0.1725)


def test_position_ladder():
    # Explicit isometry for one occupied/vacant doublet, including guard rungs.
    # Both columns are retained for coherent inputs. The last index is input.
    amp = np.zeros(LENGTH + 2)
    amp[1:-1] = np.sqrt(2 / (LENGTH + 1)) * np.sin(
        np.arange(1, LENGTH + 1) * pi / (LENGTH + 1)
    )
    z = np.diag([1.0, -1.0])
    for d in range(37):
        delta = d / 216
        h = delta * z - G * np.array([[0.0, 1.0], [1.0, 0.0]])
        prices, basis = np.linalg.eigh(h)
        gap = prices[1] - prices[0]
        out = np.zeros((2, 2, len(amp), 2))
        for i in range(2):
            for j in range(2):
                shift = np.roll(amp, i - j)
                assert abs(prices[i] - prices[j] - gap * (i - j)) < 1e-14
                # Material, pointer address, ladder, initial material.
                out += np.einsum(
                    "a,b,n,d->abnd",
                    basis[:, j],
                    basis[:, j] * basis[:, i],
                    shift,
                    basis[:, i],
                )
        error = (1 - C) * (2 * G / gap) ** 2 / 2
        assert (
            np.max(abs(out.reshape(-1, 2).T @ out.reshape(-1, 2) - np.eye(2))) < 1e-13
        )
        for i in range(2):
            assert abs(np.sum(out[:, 1 - i, :, i] ** 2) - error) < 1e-13
        miss = out[[0, 1], [1, 0]].reshape(-1, 2)
        assert np.max(abs(miss.T @ miss - error * np.eye(2))) < 1e-13
        value = gap * np.arange(len(amp))
        debit = (amp**2 @ value) * np.eye(2) - np.einsum(
            "abni,n,abnj->ij", out, value, out
        )
        assert (
            np.max(abs(debit + h - np.einsum("abni,ac,cbnj->ij", out, h, out))) < 1e-11
        )
        assert (
            np.linalg.norm(debit - (delta * z - h), 2)
            <= (1 - C) * delta * 2 * G / gap + 1e-11
        )


def test_spectral_width():
    # Zero-detuning control. The best generator coherence is the top path mode.
    for n in (1, 2, 7, 156, 157):
        e = np.ones(n - 1) / 2
        assert (
            abs(
                np.linalg.eigvalsh(np.diag(e, 1) + np.diag(e, -1))[-1]
                - cos(pi / (n + 1))
            )
            < 1e-13
        )
    assert (1 - C) / 2 < 1e-4 < (1 - cos(pi / LENGTH)) / 2
    assert (1 - C) / 6 < 0.000033
    assert (LENGTH - 1) * 2 * G > 245
