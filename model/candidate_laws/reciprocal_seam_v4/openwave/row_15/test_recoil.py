"""Check the terminal readings independently on the closed colour span."""

import json
from itertools import permutations
from pathlib import Path

import numpy as np
import pytest

from ...runner import check
from ...research.tie_code import study
from . import recoil as r

DATA = json.loads(Path(r.__file__).with_suffix(".json").read_text())


def test_receipt_and_earliest_signal():
    check(r.read(), DATA)
    assert abs(DATA["neutral"][1]["size"] - 1 / 288) < 1e-14
    for name in ("N", "P"):
        assert max(t["size"] for t in DATA[name][:9]) < 1e-14
        assert max(t["contiguous"] for t in DATA[name][:13]) < 1e-14
    a, b = DATA["N"][13], DATA["P"][13]
    assert a["size"] > b["size"] and a["contiguous"] < b["contiguous"]
    assert a["retained"] > b["retained"]


def colour():
    labels = sorted(set(permutations([1, 1, 2, 2, 3, 3])))
    tensor = study.camera.camera.singlet(((0, 1), (2, 3), (4, 5)))
    v = np.array([tensor.get(w, 0) for w in labels]) / np.sqrt(48)
    perms = []
    for i in range(5):
        perms.append(
            [labels.index(w[:i] + w[i : i + 2][::-1] + w[i + 2 :]) for w in labels]
        )
    basis = [v]
    for b in basis:
        for k in perms:
            x = b[k]
            for q in basis:
                x -= q * (q @ x)
            if np.linalg.norm(x) > 1e-10:
                basis.append(x / np.linalg.norm(x))
    assert len(basis) == 5
    m = np.array(basis).T
    return [m.T @ m[k] for k in perms]


@pytest.mark.parametrize("p", [0, 1])
def test_reduced(p):
    rotations = colour()
    names = sorted({w for w in r.source.words() if w[-1] == 4 + p})
    words = sorted(
        {
            w[:j] + (0,) + w[j:]
            for word in names
            for w in [tuple(min(1, i) if i < 4 else i for i in word[:-1])]
            for j in range(10)
        }
    )
    assert len(words) == 2520
    lookup = {w: k for k, w in enumerate(words)}
    vacancy = np.array([w.index(0) for w in words])
    sources = np.zeros((len(words), 5, 2), complex)
    for w, coefficient in study.patterns(p).items():
        sources[lookup[w + (0,)], 0, 0] = coefficient / np.sqrt(162)
        sources[lookup[(0,) + w], 0, 1] = coefficient / np.sqrt(162)
    arm = np.array([1, -1, 1j, -1j])
    v = (sources[:, :, :1] + arm * sources[:, :, 1:]) / np.sqrt(2)
    price = np.cumsum(np.array([0, 1, 1, 1, 0, -3])[words], axis=1) ** 2 / 108
    schedule = DATA["chart"]["layers"]
    for row in DATA["NP"[p]]:
        y = np.array([(abs(v[vacancy == i]) ** 2).sum(axis=(0, 1)) for i in range(10)])
        overlap = sources[:, 0].T @ v[:, 0]
        np.testing.assert_allclose(y.T, row["vacancy"], atol=2e-13, rtol=0)
        np.testing.assert_allclose(
            abs(overlap.T) ** 2, row["signed_returns"], atol=2e-13, rtol=0
        )
        active = schedule[row["count"] % len(schedule)]
        for i in range(9):
            d = price[:, i]
            if i not in active:
                v *= np.exp(-1j * d)[:, None, None]
                continue
            idx = np.array(
                [lookup[w[:i] + w[i : i + 2][::-1] + w[i + 2 :]] for w in words]
            )
            swap = v[idx].copy()
            for j, matrix in enumerate(rotations):
                use = [w[i : i + 2] == (1, 1) and w[:i].count(1) == j for w in words]
                swap[use] = matrix @ v[use]
            delta = (d - d[idx])[:, None, None] / 2
            g = np.pi / 4
            w = np.hypot(delta, g)
            phase = np.exp(-1j * (g + d[:, None, None] - delta))
            v = phase * (np.cos(w) * v - 1j * np.sin(w) / w * (delta * v - g * swap))
