"""Compare the 42-coordinate certificate to terminal colours in all 1680 words."""

from fractions import Fraction
from itertools import combinations
import json
from math import log

import numpy as np
import pytest

from . import nested_screen as n


def saved():
    return json.loads(n.OUT.read_bytes())


def test_certificate():
    data = n.report()
    assert saved() == data
    assert [data["regions"][key]["cycle_slope"] for key in n.REGIONS] == [
        "-449/9408",
        "-701/9408",
    ]
    # The connecting DG pair has a nonuniform reference.
    assert abs(data["initial_odd_on_selected_pairs"][0][1] - 1 / 3) > 0.2
    with pytest.raises(AssertionError):
        n.positive(-n.EYE, 0 * n.EYE)


def purify(drive):
    w, words, *_ = n.basis()
    x, y, d = n.preparation()
    a, b = (
        np.array(i / d, dtype=float) + drive * np.array(j / d, dtype=float)
        for i, j in zip(x, y, strict=True)
    )
    rho = (a + 1j * b) @ np.linalg.inv(w.T @ w) / 42
    np.testing.assert_allclose(rho, rho.conj().T, atol=5e-15)
    return w @ np.linalg.cholesky(rho), words


def regional(words, psi, key):
    selected = [n.LABELS.index(s) for s in key]
    remaining = [i for i in range(9) if i not in selected]
    local = words[:, selected]
    rest = words[:, remaining]
    # The other six observers need no ordering of the three names.
    residual = 3 - np.stack([(rest == x).sum(1) for x in range(3)], axis=1)
    same = local.max(1) == local.min(1)
    np.testing.assert_array_equal(residual.max(1) == 3, same)
    assert np.all((residual >= 0) & (residual <= 3))
    filled = np.zeros((27, 729, 42), dtype=complex)
    filled[local @ [9, 3, 1], rest @ (3 ** np.arange(6)), :] = psi
    m = filled.reshape(27, -1)
    return m @ m.conj().T, np.sum(np.abs(psi[same]) ** 2)


@pytest.mark.parametrize("drive", [-1 / 8, 0, 1 / 8])
def test_terminal_histories(drive):
    psi, words = purify(drive)
    start = psi.copy()
    lookup = {tuple(word): k for k, word in enumerate(words)}
    spec = saved()
    panels = {}
    for key in n.REGIONS:
        point = next(
            x
            for x in spec["regions"][key]["panels"]
            if float(Fraction(x["drive"])) == drive
        )
        panels[key] = point
    for layer in ((), ("DG",), ("GH",), ("GI", "BC"), ("CD", "BF"), ("DE", "AB")):
        for edge in layer:
            k, j = map(n.LABELS.index, edge)
            perm = words.copy()
            perm[:, [k, j]] = words[:, [j, k]]
            rows = [lookup[tuple(word)] for word in perm]
            psi = (psi + 1j * psi[rows]) / (1 + 1j)
        for key, point in panels.items():
            matrix, rate = regional(words, psi, key)
            assert rate == pytest.approx(float(Fraction(point["all_same"])), abs=1e-12)
            values = np.linalg.eigvalsh(matrix)
            sizes = np.array([1, 16, 10])
            weights = np.array([float(Fraction(s)) for s in point["sector_weights"]])
            expected = np.repeat(weights / sizes, sizes)
            np.testing.assert_allclose(values, sorted(expected), atol=1e-12, rtol=0)
            edge = weights @ np.log([1, 8, 10])
            logical = -weights @ np.log(weights / [1, 2, 1])
            assert edge + logical == pytest.approx(-values @ np.log(values), abs=1e-12)
            if drive:
                assert edge + logical < log(27) - 1e-5
            else:
                np.testing.assert_allclose(matrix, np.eye(27) / 27, atol=1e-13)
    # Purifications may differ at the end. The reduced measurement predictions agree.
    np.testing.assert_allclose(
        psi @ (psi.conj().T @ start), start @ (start.conj().T @ start), atol=1e-13
    )


def test_every_pair_all_stops():
    a, words = purify(1 / 8)
    b, _ = purify(-1 / 8)
    power = 3 ** np.arange(8, -1, -1)
    keys = words @ power
    for layer in ((), ("DG",), ("GH",), ("GI", "BC"), ("CD", "BF"), ("DE", "AB")):
        for edge in layer:
            i, j = map(n.LABELS.index, edge)
            swapped = np.searchsorted(
                keys, keys + (words[:, j] - words[:, i]) * (power[i] - power[j])
            )
            a, b = ((x + 1j * x[swapped]) / (1 + 1j) for x in (a, b))
        change = np.sum(np.abs(a) ** 2 - np.abs(b) ** 2, axis=1)
        for i, j in combinations(range(9), 2):
            assert (
                np.max(abs(np.bincount(words[:, i] * 3 + words[:, j], weights=change)))
                < 1e-13
            )
        three = (words[:, 6] == words[:, 7]) & (words[:, 7] == words[:, 8])
        assert change[three].sum() == pytest.approx(-449 / 376320, abs=1e-13)
