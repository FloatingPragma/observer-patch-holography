"""Verification of the geometry, comparator and switch work."""

import json
from pathlib import Path

import numpy as np
from scipy.linalg import expm
import networkx as nx

from ...dynamics import RATE, Sector
from ...runner import check
from . import early, flight, independent, schedule


def replay(module):
    x = module.read()
    check(x, json.loads(Path(module.__file__).with_suffix(".json").read_text()))
    return x


def test_later_bound():
    data = replay(flight)
    assert data["overlap"] > 0.264 and data["tail_bound"] < 0.0001
    n = flight.SIZE
    roots = np.exp(-2j * np.pi * np.arange(n // 2) / n)
    probe = np.exp(0.7j * np.arange(n))
    np.testing.assert_allclose(
        flight.coefficients(probe, roots), np.fft.fft(probe) / n, atol=2e-13, rtol=0
    )
    for q in (1, 3):
        v, u, p, norm = flight.packet(q)
        np.testing.assert_allclose(v, independent.arms(q), rtol=0, atol=2e-11)
        # Compute the boundary discrepancy with a separate direct integration.
        k = np.arange(131072)
        w = (k + 0.5) * 2 * np.pi / len(k) - np.pi
        b = q * q / 108
        g = RATE
        m = np.sqrt(g * g + b * b / 4)
        s = g * np.sin(m) / m
        h = independent.profile(w)
        assert 0.997 < norm < 0.999
        c = np.exp(-0.5j * b) * (np.cos(m) + 0.5j * b * np.sin(m) / m)
        f = (
            c
            * h
            * np.exp(-0.5j * w)
            / (np.cos(w / 2) + np.sqrt(np.maximum(0, s * s - np.sin(w / 2) ** 2)))
        )
        for t in (10, 11, 12, 20, 77, 1023, 32768):
            e = np.exp(-1j * t * w)
            np.testing.assert_allclose(
                [u[t], p[t]], [np.mean(h * e), np.mean(f * e)], rtol=0, atol=1e-11
            )


def test_contact_phases():
    for a in range(10):
        for b in range(10):
            for layer in range(3):
                d = np.diag([a, b]) / 108
                h = d + RATE * np.array([[1, -1], [-1, 1]])
                v = expm(1j * (layer + 1) * d) @ expm(-1j * h) @ expm(-1j * layer * d)
                np.testing.assert_allclose(
                    early.gate(b - a, layer), v[:, 0], rtol=0, atol=2e-14
                )


def test_assigned_schedules():
    rows = replay(schedule)["cases"]
    trees = [schedule.schedule(6, t, 8143) for t in (3, 100, 8143)]
    assert set(trees[0]) == set(trees[1]) == set(trees[2])
    tree = nx.Graph(trees[0])
    assert nx.is_tree(tree) and max(dict(tree.degree).values()) == 3
    assert rows[0]["cumulative_bridge_work"] < 0 < rows[2]["cumulative_bridge_work"]
    for row in rows:
        end = row["mean_square_sum"] / 108 + RATE * sum(
            1 - s for s in row["first_layer_signs"]
        )
        assert (
            abs(6 * (end - 6 / 108 - 4 * RATE) - row["cumulative_bridge_work"]) < 1e-11
        )


def test_other_basis():
    for n, t in ((1, 3), (2, 100), (3, 8143)):
        c = early.Cone(n)
        v = c.launch(1)
        for j in range(1, n + 1):
            c.sweep(v, j, t)
        z, mean = independent.propagate(n, t)
        np.testing.assert_allclose(c.separated(v, 1), z, rtol=0, atol=1e-11)
        assert abs(abs(v) ** 2 @ c.squares() - mean) < 2e-10


def test_visit_rule():
    # A local price pays on its active contact only. Directly compare a full
    # sweep with its factored formula using the registered three-holder inputs.
    for tags in ((0, 4, 5), (2, 1, 1), (5, 1, 1)):
        s = Sector(
            ((16, 12), (0, 16)), dict(zip((0, 16, 12), tags, strict=True)), (-1, -2)
        )
        eye = np.eye(len(s.words))
        direct = eye
        rotated = eye
        for j, perm in enumerate(s.swaps):
            cost = np.diag(np.asarray(s.fluxes)[:, j] ** 2 / 108)
            u = expm(-1j * (cost + RATE * (eye - eye[perm])))
            direct = u @ direct
            rotated = expm(1j * cost) @ u @ rotated
        np.testing.assert_allclose(
            direct, np.exp(-1j * s.electric)[:, None] * rotated, rtol=0, atol=1e-12
        )
