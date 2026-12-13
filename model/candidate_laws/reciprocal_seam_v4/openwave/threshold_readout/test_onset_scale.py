"""Independent mode, folded-trace and terminal charge controls."""

import json
from pathlib import Path

import networkx as nx
import numpy as np
import pytest
from scipy.linalg import expm

from ...runner import check
from . import onset_scale as o

DATA = json.loads(Path(o.__file__).with_suffix(".json").read_bytes())


def test_receipt():
    check(o.read(), DATA)


def test_tree_alternatives():
    # Test all unlabelled small trees of degree at most three in two orders.
    for n in range(2, 9):
        for graph in nx.nonisomorphic_trees(n):
            if max(dict(graph.degree()).values()) > 3:
                continue
            edges = list(graph.edges)
            perfect = len(nx.max_weight_matching(graph, maxcardinality=True)) * 2 == n
            for order in (edges, edges[::-1]):
                u = np.eye(n, dtype=complex)
                matrices = []
                for i, j in order:
                    u[[i, j]] = (
                        np.array([[1 - 1j, 1 + 1j], [1 + 1j, 1 - 1j]]) @ u[[i, j]] / 2
                    )
                    matrices.append(u.copy())
                eigenvalues, vectors = np.linalg.eig(u)
                values = [
                    z
                    for z, v in zip(eigenvalues, vectors.T, strict=True)
                    if np.max(abs(abs(np.array(matrices) @ v) ** 2 - 1 / n)) < 1e-10
                ]
                assert len(values) == 1 + int(perfect)
                assert min(abs(np.array(values) - 1)) < 1e-12
                if perfect:
                    assert min(abs(np.array(values) + 1j)) < 1e-12


@pytest.mark.parametrize("n", [6, 12])
def test_sharp_charge_prediction(n):
    result = DATA["guides"][str(n)]
    chart = DATA["chart"]
    ranks = chart["priorities"][: n - 1]
    v = np.exp(1j * np.array(result["initial"]["mid_relative_phase"])) / np.sqrt(n)
    total = 0
    for j in np.argsort(ranks):
        total += abs(v[j] - v[j + 1]) ** 2 / 2
        a, b = v[j], v[j + 1]
        v[j] = ((a + b) - 1j * (a - b)) / 2
        v[j + 1] = ((a + b) + 1j * (a - b)) / 2
        np.testing.assert_allclose(abs(v) ** 2, 1 / n, atol=1e-14)
    assert abs(total - result["initial"]["neutral_h"]) < 1e-13
    g, detuning = np.pi / 4, -4 / 108
    w = np.hypot(g, detuning)
    z = -2 * g * detuning * (np.sin(w) / w) ** 2
    for row in result["comparisons"].values():
        actual = np.array(row["first_after_plus"])[:, 0]
        np.testing.assert_allclose(actual, np.array([1 + z, 1 - z]) / n, atol=1e-13)
        assert abs(row["electric"] - 1 / 108) < 1e-12


def folded(d, g):
    a, b = np.diff(np.eye(3), axis=0)
    u = np.diag(np.exp(-1j * (d + [0, 0, 2 * g])))
    for v in [a, b]:
        u = expm(-1j * (np.diag(d) + g * np.outer(v, v))) @ u
    return u


def test_trace_symmetries_and_control():
    for g in (0.31, np.pi / 4, 1.04):
        c = np.exp(-2j * g)
        for strength in (8 / 108, 0.19, 0.38):
            broad = strength * np.arange(3)
            fine = strength * np.array([0, 1, 0])
            z = c * np.exp(-3j * strength)
            assert abs(np.linalg.det(folded(broad, g) - z * np.eye(3))) < 1e-13
            plus = np.poly(folded(fine, g))
            minus = np.poly(folded(-fine, g))
            np.testing.assert_allclose(
                minus, plus.conj() * c ** (2 * np.arange(4)), atol=1e-13
            )
    for n in ("6", "12"):
        row = DATA["guides"][n]["comparisons"]
        for name in ("broad", "fine"):
            assert abs(row[name]["shifts"][int(n) // 2]) < 1e-12
        assert row["control"]["shifts"][int(n) // 2] < -0.0071


@pytest.mark.parametrize("n", [6, 12])
def test_all_signs_vs_free_dispersion(n):
    for j, record in enumerate(DATA["guides"][str(n)]["signs"]):
        k, g = np.pi * j / n, np.pi / 4
        expected = 1 - np.cos(g) * np.cos(k) / np.sqrt(1 - (np.sin(g) * np.cos(k)) ** 2)
        assert abs(sum(record["odd"]) - expected) < 1e-12
        assert abs(record["cosine"] - np.cos(k)) < 1e-12
        if j:
            profile = np.sin(k * np.arange(1, n)) ** 2 * (2 * expected / n)
            np.testing.assert_allclose(record["odd"], profile, atol=1e-12, rtol=0)
