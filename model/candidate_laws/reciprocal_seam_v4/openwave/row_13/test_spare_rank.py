"""Rebuild all-attempt sign and load records including coherent inputs."""

from itertools import combinations
import json
from pathlib import Path

import numpy as np

from . import spare_rank as r


def effect(row):
    q = np.asarray(row) / r.s.UNIT
    a = np.diag(q[:4].astype(complex))
    for n, (i, j) in enumerate(combinations(range(4), 2)):
        x, y = q[4 + 2 * n : 6 + 2 * n] - (q[i] + q[j]) / 2
        a[i, j], a[j, i] = x - 1j * y, x + 1j * y
    return a


def test_spare():
    doc = json.loads(Path(r.__file__).with_suffix(".json").read_bytes())
    r.verify(r.read(), doc)
    rows = doc["stops"]

    def least(a):
        return np.linalg.eigvalsh(a)[0]

    err = 1e-5
    for row in rows:
        assert least(effect(row["original"])) > 0.598 + err
        assert least(effect(row["original_adjacent"])) > 0.107 + err
        if row["count"] <= 5:
            assert np.linalg.norm(effect(row["even"]) - effect(row["original"])) < 1e-8
    first = rows[0]
    fill = effect(first["spare_filled"])
    assert least(fill) > 0.4999 + err and least(-fill) > -0.50001 + err
    assert least(effect(first["even_and_filled"])) > 0.301 + err
    assert least(effect(first["adjacent"])) < 0.080 - err
    assert least(effect(rows[5]["even"])) < 0.586 - err
    assert (
        least(effect(first["original_adjacent"]) - effect(first["adjacent"]))
        > 0.02 + 2 * err
    )
    assert first["adjacent"][3] / r.s.UNIT < 0.098 - err
    last = effect(rows[5]["even"])
    assert last.diagonal().real.min() > 0.606 + err
    v = np.array([0, 0, 1, 2]) / np.sqrt(5)
    assert (v @ last @ v).real < 0.595 - err
