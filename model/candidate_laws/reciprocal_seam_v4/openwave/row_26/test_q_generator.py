"""Exact checks of the shorter test and an independent spectral control."""

import json
from fractions import Fraction as F
from itertools import product

import numpy as np

from . import q_generator as qg


def test_first_write_alone():
    # Import the signed readings, without the energy or face geometry columns.
    data = json.loads(qg.OUT.with_name("q_profile.json").read_bytes())
    first = {
        w: [F(data["edges"][k][3][i], 18) for k in ("7764/7784", "7736/7739")]
        for i, w in enumerate(data["words"])
    }
    assert qg.short(first) == [F(1, 1458), F(2, 729)]
    errors = F(2, 45)
    smallest = min(
        qg.short(
            {
                w: [
                    x + errors * s
                    for x, s in zip(v, bits[2 * i : 2 * i + 2], strict=True)
                ]
                for i, (w, v) in enumerate(first.items())
            }
        )[0]
        for bits in product((-1, 1), repeat=8)
    )
    assert smallest == 0
    raw = json.loads(qg.OUT.read_bytes())
    assert raw["first_AB_CD"] == json.loads(json.dumps(first, default=str))
    assert raw == json.loads(json.dumps(qg.report(), default=str))
    lo, hi = map(F, raw["log_slope"])
    assert F("0.00158863784") < lo < hi < F("0.00158867154")


def test_independent_face_powers():
    p, h, s, ids = qg.q.apparatus()
    g = p.chart
    data = json.loads(qg.OUT.read_bytes())
    edges = sorted({min(d, d[::-1]) for bd in g.boundary for d in bd})
    # Open truncation for this numerical control only. All edges relevant
    # to the exact first eight moments are present on the finite chart.
    index = {d: i for i, d in enumerate(edges)}
    c = np.zeros((len(g.area), len(edges)))
    for j, bd in enumerate(g.boundary):
        for d in bd:
            c[j, index[min(d, d[::-1])]] = 1 if d < d[::-1] else -1
        assert len(bd) <= 6 * g.area[j]
    k = c / np.sqrt(9 * np.array(g.area))[:, None]
    a, w = np.linalg.eigh(k @ k.T)
    assert np.min(a) > 0 and np.max(a) <= 4 / 3
    omega = np.arccos(1 - a / 2)
    for name, word in zip(qg.q.NAMES, ids, strict=True):
        e = qg.q.sharp(h, s, word, False)
        start = np.array([float(e[d]) for d in edges])
        masses = (w.T @ (k @ start)) ** 2 / a
        np.testing.assert_allclose(
            [sum(masses * a**j) for j in range(1, 9)],
            [float(F(x)) for x in data["moments"][name][1:]],
            rtol=1e-12,
            atol=1e-13,
        )
        flat = float(start @ start)
        assert abs(flat / 108 - float(F(data["centred"]))) < 1e-14
        log = (flat + sum(masses * (omega / np.sin(omega) - 1))) / 108
        lo, hi = map(F, data["words"][name])
        assert float(lo) < log < float(hi)
        # The two mode choices have different angular velocities.
        assert np.max(abs(omega - np.sin(omega))) > 0.1
        np.testing.assert_allclose(
            np.sin(omega) ** 2, a * (1 - a / 4), atol=1e-13, rtol=0
        )
