"""Replay the sharp controls and compare entire monitored word histograms."""

import json
from math import log2

import numpy as np
from scipy.linalg import expm

from . import individual_entropy as ie


def test_catalogue_and_relative_excess():
    data = json.loads(ie.OUT.read_bytes())
    assert data == ie.records()
    assert data["shot_zero"]["strict_LU_UL"]["counts"] == [6253198, 6248172]
    for r in data["isolated"]:
        calc = ie.source.compare(r["field"], r["launch"] == "UL")
        p = r["probabilities"]
        for key, v in p.items():
            assert abs(calc["terminal"][key] - v) < 1e-12
        odd = r["entropy_bits"]["odd"] + r["odd_kl_bits"] - log2(1.5)
        assert abs(odd - p["odd"]) < 2e-12
        lo, hi = ie.source.infer(p["p1"], p["p2"], odd)["excess"]
        assert lo < calc["native"]["excess"] < hi
        assert hi - lo < 2e-6
    for a, b in zip(data["isolated"][::2], data["isolated"][1::2], strict=True):
        assert a["entropy_bits"] == b["entropy_bits"]
        assert a["excess_interval"][1] < b["excess_interval"][0]
        assert a["odd_kl_bits"] < b["odd_kl_bits"]


def test_fixed_schedule_word_complement():
    x = np.array([[0, 1], [1, 0]])
    z = np.diag([1, -1])
    for f in (0, -1):
        d = (2 * f + 3) / 72
        h = -np.pi / 4 * x - d * z
        replies = np.ones((1, 2))
        prev = np.eye(2)
        for t, basis in [
            (1, np.array([[1, 1], [-1, 1]]) / np.sqrt(2)),
            (3, np.eye(2)),
            (2, expm(0.34j * x)),
            (1, np.eye(2)),
        ]:
            turn = basis.conj().T @ expm(-1j * t * h) @ prev
            kernel = abs(turn) ** 2
            if len(replies) == 1:
                replies = kernel
            else:
                replies = np.vstack(
                    [r * kernel[:, i % 2, None] for i, r in enumerate(replies)]
                )
            prev = basis
        np.testing.assert_allclose(replies[:, 0], replies[::-1, 1], atol=1e-14, rtol=0)
        np.testing.assert_allclose(replies.sum(axis=0), 1, atol=1e-14, rtol=0)
        assert abs(ie.entropy(replies[:, 0]) - ie.entropy(replies[:, 1])) < 1e-13
