"""Check the two bases, native contacts, spanning steps and blind alternatives."""

import json
from pathlib import Path

import numpy as np

from . import two_charts as c


def test_rates():
    d = json.loads(Path(c.__file__).with_suffix(".json").read_bytes())
    assert c.read() == d
    assert len(d["settings"]) == 9
    for name in ("A", "B", "hold", "whole", "fair"):
        assert all(x[2] == 0 for x in d["records"][name])
    assert d["records"]["A"] == d["records"]["B"] == d["records"]["fair"]
    assert (
        d["records"]["A"] == [[c.UNIT, 0, 0]] * 6 + [[c.UNIT // 2, c.UNIT // 2, 0]] * 3
    )
    assert d["records"]["selective"][-1][2] == 444444444
    assert all(x[2] == 0 for x in d["records"]["selective"][:-1])
    edges = tuple(tuple(q["edge"]) for q in d["chart"]["contacts"])
    for i in range(2):
        # Both electric terms remain on every colour input.
        u = c.native(edges, i)
        assert (
            np.linalg.norm(
                u * np.exp(5j / 108) - ((1 - 1j) * np.eye(9) + (1 + 1j) * c.SWAP) / 2
            )
            < 1e-12
        )


def test_two_spans():
    v = np.column_stack([c.CHARTS[b][:, 3 * i + j] for b, i, j in c.TESTS])
    assert np.linalg.svd(v, compute_uv=False).min() > 0.207
    for b in c.CHARTS:
        assert np.linalg.norm(b.conj().T @ b - np.eye(9)) < 1e-12
    gram = abs(v[:, :6].conj().T @ v[:, :6])
    assert np.max(abs(gram[:3, 3:] - 1 / 3)) < 1e-12
    plus = (v[:, 6:] + c.SWAP @ v[:, 6:]) / np.sqrt(2)
    minus = (v[:, 6:] - c.SWAP @ v[:, 6:]) / np.sqrt(2)
    for bank, rank, overlap in [
        (v[:, :6], 6, 1 / 3),
        (plus, 3, 1 / 3),
        (minus, 3, 1 / np.sqrt(3)),
    ]:
        assert np.linalg.matrix_rank(bank) == rank
        if bank.shape[1] == 3:
            assert np.max(abs(abs(bank[:, :2].conj().T @ bank[:, 2]) - overlap)) < 1e-12
    assert np.linalg.norm(v[:, :6].conj().T @ minus) < 1e-12


def test_every_omission_and_one_chart():
    for k, op in enumerate(c.omissions()):
        assert np.linalg.norm(op.conj().T @ op - np.eye(9)) < 1e-11
        fail = c.rates([op])[:, 2]
        assert fail[k] > 0.4444 and np.max(abs(np.delete(fail, k))) < 1e-11
    ctrl = c.control()
    for j in range(9):
        assert abs(ctrl[j, j]) ** 2 + abs(ctrl[3 * (j % 3) + j // 3, j]) ** 2 > 0.999999
