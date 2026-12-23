"""Audit the settings without the real ray detector or the probability fitter."""

import json
from itertools import product
from pathlib import Path

import numpy as np
from flint import ctx
from scipy.optimize import minimize_scalar

from ..return_vote import run
from . import hardware, panel, sequential, sharp, spectroscopy


def test_gate_on_each_allowed_pair():
    v = sequential.chart()
    gram = v @ v.T
    sigma = np.array([[[0, 1], [1, 0]], [[0, -1j], [1j, 0]], [[1, 0], [0, -1]]])
    a = np.einsum("ni,ijk->njk", v, sigma)
    identity = np.eye(2)
    sym = (np.eye(4) + np.eye(4)[[0, 2, 1, 3]]) / 2
    inputs = np.array(
        [
            sym @ np.kron(identity + u, identity + w) @ sym
            for u, w in product(a, repeat=2)
        ]
    )
    inputs /= np.trace(inputs, axis1=1, axis2=2)[:, None, None]
    with ctx.workprec(160):
        for i, j in product(range(12), repeat=2):
            if gram[i, j] < -0.99:
                continue
            rho = sym @ np.kron(identity + a[i] / 3, identity + a[j] / 3) @ sym
            eigen, vectors = np.linalg.eigh(rho / np.trace(rho))
            group = 0 if i == j else 1 if gram[i, j] > 0 else 2
            np.testing.assert_allclose(
                eigen[:0:-1], spectroscopy.forecast(group), atol=2e-15, rtol=0
            )
            basis = vectors[:, :0:-1]
            expected = np.einsum("ia,nij,ja->na", basis.conj(), inputs, basis).real
            if i == j:
                got = np.array(
                    [
                        spectroscopy.read.forecast(u, w, axis=i)[[0, 2, 1]]
                        for u, w in product(range(12), repeat=2)
                    ]
                )
            else:
                rates = []
                for x, y, z, d, b in sharp.axes(i, j, ctx.prec):
                    x, y, z = np.asarray([x, y, z], dtype=float)
                    bias = float(d) * (v @ z)
                    t = float(b) * (np.outer(x, x) - np.outer(y, y)) + np.outer(z, z)
                    rates.append(
                        (1 + bias[:, None] + bias[None, :] + v @ t @ v.T) / (3 + gram)
                    )
                got = np.array(rates)[[0, 2, 1]].reshape(3, -1).T
            np.testing.assert_allclose(got, expected, rtol=0, atol=4e-15)


def test_separate_deliveries():
    mesh, desk = sharp.setup()

    def book(arm):
        value = panel.settled(mesh, desk, 23225001, arm, alternative=sharp.Spectrometer)
        return json.loads(json.dumps(run.archive(value)))

    first, second = book("ordinary"), book("direct")
    read = spectroscopy.trial(first, second, hardware.layout(desk), run.calibration())
    assert len(read) == 12
    assert all(0 <= g < 3 and 0 <= k < 3 for g, k in read)


def test_saved_composite_null():
    data = json.loads(Path(__file__).with_name("spectrum.json").read_bytes())
    counts = np.array([p["counts"] for p in data["orbits"]])
    assert counts.sum() == 12 * len(sharp.SEEDS)
    for check, item in zip(spectroscopy.grade(counts), data["orbits"], strict=True):
        assert check["rejected"] == item["rejected"] == []
        np.testing.assert_allclose(check["tails"], item["tails"], rtol=1e-8)
        row = np.array(item["counts"])
        weights = np.array(item["expected"])

        def log_gain(z):
            alt = np.array([1.0, z, z * z])
            return row @ np.log(weights * alt.sum() / alt)

        opt = minimize_scalar(
            log_gain, bounds=(1e-5, 1), method="bounded", options={"xatol": 1e-10}
        )
        assert abs(opt.fun - item["log_ratio"]) < 1e-7
        assert abs(check["log_ratio"] - item["log_ratio"]) < 1e-7
