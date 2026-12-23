"""Cross-check the spectral formula with the full symmetric projection and raw chains."""

import json
from itertools import product
from math import sqrt, isqrt
from pathlib import Path

import numpy as np
from flint import ctx

from ..law import vertices
from . import generate, measure, spectrum


def axes():
    directions = np.array(vertices, dtype=float)
    directions[abs(directions) == 2] *= (1 + sqrt(5)) / 4
    directions /= np.linalg.norm(directions, axis=1, keepdims=True)
    return directions


def test_last_word_and_spectrum():
    v = axes()
    l = 1 + v @ v.T
    sigma = np.array([[[0, 1], [1, 0]], [[0, -1j], [1j, 0]], [[1, 0], [0, -1]]])
    a = np.einsum("ai,ijk->ajk", v, sigma)
    effects = np.array([np.kron(np.eye(2) + p, np.eye(2) + p) / 16 for p in a])
    sym = (np.eye(4) + np.eye(4)[[0, 2, 1, 3]]) / 2
    with ctx.workprec(160):
        for i, j in product(range(12), repeat=2):
            if l[i, j] < 1e-12:
                continue
            group, g = measure.align(i, j)
            assert g[i] == 0 and g[j] == group
            r, s, table = spectrum.coefficients(i, j)
            split = np.array(table, dtype=float)
            assert np.isfinite(split).all()
            weights = np.array([float(r), 1, float(s)])
            reduced = (l @ l)[i] * (l @ l)[j]
            np.testing.assert_allclose(split[:, 3], reduced / reduced.sum(), atol=1e-14)
            rho = sym @ np.kron(np.eye(2) + a[i] / 3, np.eye(2) + a[j] / 3) @ sym
            eigen, vectors = np.linalg.eigh(rho / np.trace(rho))
            np.testing.assert_allclose(
                eigen[:0:-1], weights / weights.sum(), atol=1e-14, rtol=0
            )
            a3 = vectors[:, :0:-1]
            response = np.einsum("ij,mik,kj->mj", a3.conj(), effects, a3)
            np.testing.assert_allclose(split[:, :3], response, atol=1e-14, rtol=0)
    assert isqrt(109456) == 330 and 330**2 < 109456


def test_second_addition_unused():
    code = generate.run.calibration()
    for size in (20, 80):
        rec = generate.trial(size, 23139001)
        doc = json.loads(json.dumps(rec))
        plans = generate.setup(size)[-1]
        answer = measure.readings(doc, plans, code)
        assert len(answer) == 12
        for home in {p[0] for p in plans.values()}:
            if home != 0:
                doc["journal"][str(home)][1] = None
        assert measure.readings(doc, plans, code) == answer


def test_certified_profile():
    data = json.loads(Path(__file__).with_name("measured.json").read_bytes())
    for size, panel in data.items():
        counts = np.array([item["counts"] for item in panel["orbits"]])
        assert counts.sum() == 12 * len(generate.SEEDS[int(size)])
        checked = measure.grade(counts, panel["manifest"])
        for orbit, saved in zip(checked["orbits"], panel["orbits"], strict=True):
            assert orbit["rejected"] == saved["rejected"]
            np.testing.assert_allclose(orbit["min_tail"], saved["min_tail"], rtol=1e-9)
            bound = saved["profile"]
            if bound is not None:
                other = orbit["profile"]
                assert other["log_upper"] >= bound["log_lower"]
                assert other["log_lower"] <= bound["log_upper"]
