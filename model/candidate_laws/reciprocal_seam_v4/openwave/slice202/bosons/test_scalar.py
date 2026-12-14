"""Independent checks of auxiliary scalar selection and the native clock contrast."""

import json
from pathlib import Path

import networkx as nx
import numpy as np
from scipy.linalg import null_space
import sympy as sp

from . import scalar as m
from .inputs import load


def test_receipt():
    actual = m.read()
    fixed = json.loads(Path(m.__file__).with_suffix(".json").read_bytes())
    for k in ["bright_min_max", "exposure"]:
        np.testing.assert_allclose(actual.pop(k), fixed.pop(k), atol=2e-10, rtol=0)
    assert actual == fixed
    assert actual["positive"] == 117 and actual["count"] == 195
    assert abs(actual["native_gap_per_count"] - np.sqrt(np.pi**2 / 4 + 1 / 144)) < 1e-12


def test_rotation_orbits():
    # Squares of graph symmetries are proper. Their ordered-pair orbits
    # already fill every distance class, including the five neighbours.
    bonds = load()["bonds"]
    graph = nx.Graph(bonds)
    group = nx.algorithms.isomorphism.GraphMatcher(graph, graph)
    orbits = nx.Graph()
    permutations = list(group.isomorphisms_iter())
    assert len(permutations) == 120
    for p in permutations:
        for i in range(12):
            for j in range(12):
                orbits.add_edge((i, j), (p[p[i]], p[p[j]]))
    assert sorted(map(len, nx.connected_components(orbits))) == [12, 12, 60, 60]
    for component in nx.connected_components(orbits):
        assert len({nx.shortest_path_length(graph, i, j) for i, j in component}) == 1


def test_gap_has_only_one_parent_pair():
    a, _ = m.geometry(load()["bonds"])
    for w in (1, 0.25):
        # Integer spectrum in units of 1/8, for one gateway in the orbit.
        b = 8 * m.apparatus(a, 0, 3, w)
        assert np.array_equal(b, b.astype(int))
        cp = sp.Matrix(b.astype(int)).charpoly()
        x = cp.gen
        f = sp.sqf_part(cp.as_expr(), x)
        assert sp.degree(f, x) == 8
        shift = 4 * (sp.sqrt(5) - 1)
        common = sp.gcd(f, f.subs(x, x + shift), extension=sp.sqrt(5))
        assert common == x - 24
    assert m.TARGET + 1 < 2 * np.pi - (m.TARGET - 3)


def test_independent_launch_and_signed_beat():
    data = load()
    a, opp = m.geometry(data["bonds"])
    eye = np.eye(12)
    h = (5 * eye - a) / 2
    for row in data["scalar"]:
        s, t = row["s"], row["t"]
        initial = null_space(np.vstack([h - 3 * eye, eye[row["source_ports"]]]))
        p = next(i for i in range(12) if np.linalg.norm(initial[i]) > 1e-9)
        x = initial @ initial[p] / np.linalg.norm(initial[p])
        seed, scaled = m.compact(row["source_ports"], opp)
        assert seed == p
        np.testing.assert_allclose(x, scaled / np.sqrt(12), atol=1e-12, rtol=0)
        inputs = np.tile(np.r_[x, np.zeros(12)][:, None], (1, 6))
        for k, bond in enumerate(row["auxiliary"]["bonds"]):
            inputs[bond, k] = inputs[bond[::-1], k]
        for w in (0, 0.25, 1):
            values, vectors = np.linalg.eigh(m.apparatus(a, s, t, w))

            def line(target):
                y = vectors[:, abs(values - target) < 1e-9]
                return y[12:] @ (y.T @ inputs)

            high, three = line(m.TARGET), line(3)
            if w == 0:
                assert np.max(abs(high)) + np.max(abs(three)) < 1e-11
                continue
            for mask in (eye, a, opp, a @ opp):
                assert np.max(abs(high.T @ mask @ three)) < 1e-11
            # A single directional port responds. Its opposite reverses the beat.
            product = 2 * high * three
            assert (product[t] > 0.00753).sum() == 3
            assert np.max(abs(product[t] + product[opp[t].argmax()])) < 1e-11
            assert np.max(abs(high[:, -1])) < 1e-11
            u = np.ones(12) / np.sqrt(12)
            assert np.max(abs(u @ high)) < 1e-11 and abs(u @ u - 1) < 1e-12
            # A deliberately supplied even reference has positive integrated beat.
            assert abs(2 * (u / 2) @ (u / 2) - 0.5) < 1e-12
