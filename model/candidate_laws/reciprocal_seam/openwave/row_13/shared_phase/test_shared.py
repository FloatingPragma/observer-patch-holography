"""Rebuild the 486 comparisons in the edge basis and challenge the controls."""

from itertools import product
import json
from pathlib import Path

import numpy as np
import pytest

from model.candidate_laws.reciprocal_seam.openwave.row_13.shared_phase import (
    observe as o,
)


@pytest.fixture(scope="module")
def setup():
    record = json.loads((Path(__file__).parent / "result.json").read_bytes())
    data, g, c, m, prior, _ = o.drive.setup(False)
    edges = sorted(g.edges)
    C = c.C
    lam, U = np.linalg.eigh(C @ np.diag(1 / c.area.astype(float)) @ C.T)
    assert sum(lam > 0.1) == 26
    lam, U = lam[-26:], U[:, -26:]
    nu = np.sqrt(lam * (1 - lam / 36))
    P = np.eye(105) - U @ U.T
    D = c.D
    np.testing.assert_allclose(P, D.T @ np.linalg.pinv(D @ D.T) @ D, atol=1e-12)
    _, W = o.graph(c, m)
    assert np.linalg.eigvalsh(np.asarray(W, float) - (U / (36 * nu)) @ U.T)[0] > -1e-12
    return record, data, prior, edges, lam, U, P, nu


def direct(setup, row, n=None):
    record, data, prior, edges, lam, U, P, nu = setup
    t = row["wait"] if n is None else n
    c = row["center"]
    order = [c] + [j for j in range(3) if j != c]
    d = np.zeros((3, 105))
    d[np.arange(3), row["seams"]] = row["currents"]
    d = d[order]
    basis = np.array(list(product([0, 1], repeat=3)))
    kappa = -t * d @ P @ d.T / 54
    np.fill_diagonal(kappa, 0)
    target = np.pi * np.array([[0, 1, 1], [1, 0, 0], [1, 0, 0]])
    eps = np.angle(np.exp(1j * (kappa - target)))
    theta = 0.5 * np.diag(basis @ kappa @ basis.T) - 0.5 * basis @ eps.sum(axis=1)
    x = basis @ d @ U / np.sqrt(36 * nu)
    omega = t * np.arccos(1 - lam / 18)
    theta -= x**2 @ np.sin(omega)
    overlap = np.exp(-((x[:, None, :] - x[None, :, :]) ** 2) @ (1 - np.cos(omega)))
    G = overlap * np.exp(1j * (theta[:, None] - theta[None, :])) / 8
    assert np.linalg.eigvalsh(G).min() > -1e-11
    assert abs(np.trace(G) - 1) < 1e-10
    # Use direct bit flips and signs instead of Kronecker products.
    reports = []
    for mask, parity in [(4, 1), (7, -1), (5, -1), (6, -1)]:
        reports.append(
            sum(
                parity
                * (-1) ** int(sum(basis[j, int(mask in (4, 7)) :]))
                * G[j, j ^ mask].real
                for j in range(8)
            )
        )
    return np.array(reports), G


@pytest.mark.parametrize(
    "name,route", product(["neutral", "positive"], ["launch", "together", "apart"])
)
def test_every_assignment(setup, name, route):
    record, data, prior, edges, *_ = setup
    item = record["cases"][name][route]
    s = prior[name]["start"] if route == "launch" else prior[name][route]["end"]
    assert item["count"] == len(item["readings"]) == 81
    assert item["lower"] == min(t["lower"] for t in item["readings"])
    for row, word in zip(item["readings"], data[name]["rows"], strict=True):
        q = dict(zip(s, word["q"], strict=True))
        for group, (idx, jump) in enumerate(
            zip(row["seams"], row["currents"], strict=True)
        ):
            left, r = edges[idx]
            assert {left, r} <= set(s[group * 3 : group * 3 + 3])
            assert q[r] - q[left] == jump != 0
        readings, G = direct(setup, row)
        np.testing.assert_allclose(
            readings, np.array(row["products"]) / record["unit"], atol=2e-9, rtol=0
        )
        assert readings @ [1, -1, 1, 1] >= row["lower"] / record["unit"]
        assert (row["lower"] - 4 * record["error"]) / record["unit"] > np.sqrt(8)
        assert abs(np.diag(G).sum() - 1) < 1e-10


def test_no_flight_or_marked(setup):
    r = setup[0]["native"]
    for n in (0, 1):
        vals, _ = direct(setup, r, n)
        assert abs(vals @ [1, -1, 1, 1]) <= 2 + 1e-10
    vals, G = direct(setup, r)
    np.testing.assert_allclose(vals, np.array(r["products"]) / 1e9, atol=1e-9, rtol=0)
    marked = np.diag(np.diag(G))
    assert all(marked[j, j ^ flip] == 0 for j in range(8) for flip in (4, 5, 6, 7))
    assert vals @ [1, -1, 1, 1] > 3.7


def test_receipt(setup):
    assert o.run() == setup[0]
