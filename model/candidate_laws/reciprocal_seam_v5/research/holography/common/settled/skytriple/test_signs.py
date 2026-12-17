"""Exact small controls of both budgets and the two-round derivative."""

import json
from fractions import Fraction as F
from itertools import product
from math import asin, log
from pathlib import Path

import numpy as np
import pytest
from scipy.optimize import brentq

from ..journey.test_readings import assert_same
from ..sky import balls
from . import signs as s


def test_replay():
    saved = json.loads(Path(s.__file__).with_name("result.json").read_text())
    assert_same(s.run(), saved)
    assert saved["source"]["pair_transcripts"] == 17


def test_decoder_censor():
    z = np.array([True, False] * 4)
    with pytest.raises(ValueError):
        s.decode(z[:3], z[:2], np.array([100]), np.array([40]))
    with pytest.raises(ValueError):
        s.pair_decode(z[:2], z[:1], np.array([100]), np.array([40]))
    # Compare the two decoding orders, including all sign strings and hidden coin branches.
    p = F(7, 8)
    for j in (0, 36, 37, 100, 164, 165, 191):
        prob = F(0)
        for v in product([False, True], repeat=3):
            args = (np.array(v), np.array([j]), np.array([12]))
            a = s.decode(z[:3], *args)
            b, n = s.pair_decode(z[:2], *args)
            assert n == (2 + int(v[0] == v[1]) if 37 <= j < 165 else 0)
            assert np.array_equal(a, b)
            if a[0]:
                prob += p ** sum(v) * (1 - p) ** (3 - sum(v))
        assert prob == (1 if j < 37 else (p**3 + (1 - p) ** 3 if j < 165 else 0))


def test_nonadditive():
    target = balls.volume(0.5, asin(0.75))

    def entropy_plus_edge(x):
        q = 1 - x
        c = brentq(lambda u: balls.volume(q, u) - target, 0, np.pi / 2)
        p = (1 + np.sin(c)) / 2
        u = float(s.A)
        ass = float(s.M) + (2 / 3) * (p**3 + (1 - p) ** 3)
        h = (1 - q) * u + q * ass
        p11 = (1 - q) ** 2 * u * u + 2 * q * (1 - q) * u * ass
        for v in product([True, False], repeat=4):
            w = p ** sum(v) * (1 - p) ** (4 - sum(v))
            a = float(s.E if v[0] == v[1] == v[2] else s.M)
            b = float(s.E if v[1] == v[2] == v[3] else s.M)
            p11 += q * q * w * a * b
        pair = np.array([p11, h - p11, h - p11, 1 + p11 - 2 * h])
        return -np.log(pair) @ pair / 2 + 2 * log(2)

    d = (entropy_plus_edge(0.50001) - entropy_plus_edge(0.49999)) / 0.00002
    assert abs(d - s.entropy_control()["two_round_residual_per_primary"]) < 1e-8


def test_reserved_supply():
    for q in (F(1, 4), F(1, 2), F(3, 4)):
        for m in (1, 2, 5, 10):
            miss, extra = s.block_cost(q, m)
            bound = np.exp(-43 * float(q) * m / 450)
            assert miss < bound and extra < 5 * bound / float(q)
