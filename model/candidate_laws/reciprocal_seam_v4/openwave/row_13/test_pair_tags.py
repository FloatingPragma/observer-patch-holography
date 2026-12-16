"""Verify completeness and all joint frequencies of the common pair detector."""

from collections import Counter
from itertools import product
import json

import numpy as np

from . import pair_tags as p


def test_nine_effects():
    eye = np.eye(3)
    rays = np.array(
        [
            (eye[(i + 1) % 3] - np.exp(2j * np.pi * t / 3) * eye[(i + 2) % 3])
            / np.sqrt(2)
            for i, t in p.NAMES
        ]
    )
    effects = np.array([np.kron(v, v) for v in rays])
    swap = np.eye(9).reshape(3, 3, 9).transpose(1, 0, 2).reshape(9, 9)
    np.testing.assert_allclose(
        2 / 3 * effects.T @ effects.conj(), (np.eye(9) + swap) / 2, atol=1e-14
    )
    assert np.linalg.matrix_rank(np.array([np.kron(v, v.conj()) for v in rays])) == 9


def test_discrimination_and_stopped_rates():
    receipt = json.loads(p.OUT.read_bytes())
    assert receipt == p.result()
    poly = p.expansion()
    marginal = Counter()
    for names in product(p.NAMES, repeat=3):
        a, b = p.rates(poly, names)
        assert a == (9 if p.kind(names) == "allowed" else 0)
        for group, name in enumerate(names):
            marginal[group, name, 0] += a
            marginal[group, name, 1] += b
    assert len(marginal) == 54 and set(marginal.values()) == {432}
    assert receipt["counts"]["repeat"] == [225, 0, 972]
    assert receipt["counts"]["line"] == [72, 0, 324]
    for k, cut in (("free_both", (6180, 4230)), ("marked_repeat", (640, 420))):
        for s, value in zip("NP", cut, strict=True):
            assert receipt["success_floor_ppm"][k][s] >= value
