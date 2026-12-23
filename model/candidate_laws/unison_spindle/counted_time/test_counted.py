"""Cross-check the certificate without shortest paths or convolution."""

from fractions import Fraction
import json

import numpy as np
import pytest

from ...chime.sphere import adjacency, sphere
from . import certificate as c


def graph(level):
    links = adjacency(sphere(level))
    return np.column_stack([np.arange(len(links)), links])


def test_deliveries():
    assert c.report() == json.loads((c.HERE / "measured.json").read_bytes())


def enumerate_events(parents):
    # For each possible centre follow actual imports in both directions.
    n = len(parents)
    children = [set() for _ in range(n)]
    for v, row in enumerate(parents):
        for u in row:
            children[u].add(v)

    def cone(i, edges):
        result = [{i}]
        for _ in range(16):
            result.append({v for u in result[-1] for v in edges[u]})
        return result

    h = np.zeros((n, 41), dtype=np.int64)
    j = np.zeros_like(h)
    imports = parents.tolist()
    for i in range(n):
        later = cone(i, children)
        earlier = cone(i, imports)
        for begin, end, dst in [(0, 16, h), (0, 8, j), (8, 16, j)]:
            for t in range(begin + 1, end):
                ids = list(later[t - begin] & earlier[end - t])
                dst[ids, t : t + 25] += c.STARTS
    return h, j


def test_column_by_column():
    root = c.HERE.parent
    key = c.KEYS[0]
    row = json.loads((root / "manifest.json").read_bytes())[key]
    parents, _ = c.read(root, key, row)
    np.testing.assert_array_equal(np.sort(parents, axis=1), np.sort(graph(2), axis=1))
    h, j = enumerate_events(parents)
    a, b, _ = c.masks(parents)
    np.testing.assert_array_equal(h, c.total(a))
    np.testing.assert_array_equal(j, c.total(b))
    # For each interior event test the exact obstruction at a 1/6 allowance.
    assert (119 * h[:, 1:-1] < 405 * j[:, 1:-1]).all()
    assert np.count_nonzero(j) == 320 * 39
    assert (h * 39079 <= 132891 * j).all()
    assert np.any((h * 39079 == 132891 * j) & (j > 0))


def test_scope_and_comparisons():
    a = c.certify(graph(2))
    assert Fraction(a["relative_error_at_least"]) > Fraction(1, 6)
    assert Fraction(a["equal_halves_at_least"]) > Fraction(2, 5)
    extra = a["outside_parent_at_least"]
    assert Fraction(extra["equal_one_sixth"]) > Fraction(2, 5)
    assert Fraction(extra["variable_exact"]) > Fraction(2, 7)
    assert 0 < Fraction(extra["variable_one_sixth"]) < Fraction(1, 1000)
    assert a["counts"] == {"8": [93, 97], "16": [571, 615]}
    # The same numerical certificate is too weak on a finer graph.
    # Structural control only. No claim about its settlements.
    with pytest.raises(ValueError, match="no exclusion"):
        c.certify(graph(3))


def test_reader_rejects_missing_parent():
    p = graph(2)
    p[0, 0] = p[0, 1]
    with pytest.raises(ValueError, match="self-retention"):
        c.masks(p)


def test_custody():
    root = c.HERE.parent
    key = c.KEYS[0]
    row = json.loads((root / "manifest.json").read_bytes())[key]
    row["files"]["pass.npz"] = "0" * 64
    with pytest.raises(ValueError, match="pass.npz"):
        c.read(root, key, row)
