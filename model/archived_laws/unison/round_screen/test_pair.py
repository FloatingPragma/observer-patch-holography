"""Independent ideal quadrature, quantum order, and single receipt replay."""

import json
from pathlib import Path
from types import SimpleNamespace

import numpy as np

from . import pair


def test_gauss_legendre_angular_quadrature():
    # Exact on products of spherical harmonics through degree 4.
    z, weights = np.polynomial.legendre.leggauss(6)
    area = np.repeat(weights / 22, 11)
    z = np.repeat(z, 11)
    t = np.arange(len(z)) * (2 * np.pi / 11)
    r = np.sqrt(1 - z**2)
    xyz = np.column_stack([r * np.cos(t), r * np.sin(t), z])
    x = xyz @ xyz.T
    D, A, B = pair.ideal(x)
    np.testing.assert_allclose(pair.square(D), A, atol=1e-14)
    np.testing.assert_allclose(2 * pair.square(A), B, atol=1e-14)
    columns = []
    for ell, d in enumerate(D):
        P = d * np.exp(ell + 0.5) * np.sqrt(np.outer(area, area)) * (2 * ell + 1)
        eig, V = np.linalg.eigh(P)
        columns.append(V[:, eig > 0.5])
    V = np.column_stack(columns)
    np.testing.assert_allclose(V.T @ V, np.eye(25), atol=1e-13)
    out = pair.extend(V, area, x, A, B)
    for view in out["views"]:
        assert view["max_abs"] < 1e-13


def test_ordered_real_quadratures_at_complex_lag():
    G = np.array([[[1.1, 0.35], [0.35, 0.7]]])
    s = SimpleNamespace(area=np.ones(1), radius=1)
    E = np.array([1.9])
    _, pos, neg, anom = pair.contractions(s, np.eye(1), np.ones(1), E, G)
    unit = 4 * np.pi * pair.bands.SPEED / pair.bands.CELL
    ordered = G[0] + 0.5j * np.array([[0, 1], [-1, 0]])
    for midpoint in [0, 0.7]:
        angle = (midpoint - 0.5j) * E[0]
        row = np.array([np.cos(angle), np.sin(angle)])
        expected = unit * row @ ordered @ row.conj()
        np.testing.assert_allclose(
            pos + neg + (anom * np.exp(-2j * E * midpoint)).real, expected
        )


def test_single_series():
    r = pair.run()
    saved = json.loads(Path(pair.__file__).with_suffix(".json").read_text())
    quiet = json.loads(Path(pair.quiet.__file__).with_suffix(".json").read_text())
    assert r["receipts"] == saved["receipts"] == quiet["receipts"]
    assert r["pairs"] == 642**2 and r["age"] == 96
    for k in ("occupation", "anomalous"):
        np.testing.assert_allclose(r["quiet"][k], quiet["quiet"][-1][k], atol=1e-11)
    np.testing.assert_allclose(r["center_power"], saved["center_power"], atol=1e-8)
    for tag in ["positive", "drop_two_quartets", "full_centered_midpoint_zero"]:
        for k in "DAB":
            for a, b in zip(r[tag][k]["lines"], saved[tag][k]["lines"], strict=True):
                for name in a:
                    np.testing.assert_allclose(a[name], b[name], atol=1e-10)
    assert r["positive"]["B"]["lines"][4]["relative_rms"] < 0.047
    assert r["drop_two_quartets"]["B"]["lines"][4]["relative_rms"] > 0.29
    assert max(v["max_abs"] for v in r["latitude"]["views"]) < 0.015
