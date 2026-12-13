"""Check the comparison against a direct seam evolution, flag losses and bad controls."""

import json
from copy import deepcopy
from itertools import product
from math import ceil, log
import numpy as np
import pytest

from . import acquire as a, read as r, verify as v


def load(name):
    return json.loads((r.HERE / (name + ".json")).read_bytes())


def test_complete():
    record = load("reports")
    assert record == a.run(False)
    result = r.assess(record)
    assert result == load("comparison")
    assert (
        len(result["refitted"]) == 139
        and sum(x[0] > 0 for x in result["refitted"].values()) == 28
    )
    assert {int(k.split("/")[0]) for k, x in result["fixed"].items() if x[0] > 0} == {
        14,
        42,
        43,
        44,
    }
    assert result["fixed"][r.ANCHOR][0] == 0.000160641
    assert result["refitted"]["43/2/1"][0] == 0.000020282
    assert all(x[1] < 0 for x in result["controls"].values())
    for key, interval in result["refitted"].items():
        _, n, m = key.split("/")
        if n == m:
            assert interval[0] <= 0
    # Check the two separate marginals after a shuffle.
    bank = np.array(record["records"][r.ANCHOR])
    shuffled = np.array(record["shuffled"])
    np.testing.assert_array_equal(shuffled[:, [0, 16, 17]], bank[:, [0, 16, 17]])
    assert np.max(abs((shuffled - bank).reshape(3, 2, 18).sum(axis=1))) <= 2


def test_independent_field():
    c = v.charts()
    f, g, H, _ = a.fixture(False)
    for t, n, m in a.settings():
        h = v.propagate(c, t, n, m)
        np.testing.assert_allclose(h, a.histories(f, g, H, t, n, m), atol=1e-11, rtol=0)
        # Reconstruct the transposed Choi matrix from recorded inputs alone.
        sign = r.recover(a.observe(h))
        Jt = (sign @ r.PAULI.reshape(64, 64)).reshape(8, 8) / (16 * r.UNIT)
        np.testing.assert_allclose(
            Jt.reshape(2, 4, 2, 4).transpose(2, 1, 0, 3).reshape(8, 8),
            h / 16,
            atol=1e-12,
            rtol=0,
        )
        if m == n:
            assert np.linalg.eigvalsh(Jt)[0] > -1e-11


def test_unconditional():
    record = load("reports")
    ports = load("ports")
    assert ports == v.receipt()
    for key, b in ports["banks"].items():
        assert (
            np.max(abs(np.array(v.signs(b)) - r.recover(record["records"][key]))) <= 5
        )
    assert ports["bounds"][r.ANCHOR][0] == 0.000323332
    assert ports["no_correction"][1] < 0
    assert ceil(2 * log(2 * 64 / 0.01) / 1e-12) < 2**45
    # Verify the witness weights by independent tensor product expansion.
    direction = load("comparison")["direction"]
    vec = np.array([complex(x, y) for x, y in direction])
    m = vec.reshape(2, 2, 2)
    for w, (x, y, z) in zip(
        r.weights(direction), product(a.AXES, repeat=3), strict=True
    ):
        assert np.einsum("abc,ad,be,cf,def", m.conj(), x, y, z, m) == w


def test_loss():
    data = load("reports")
    b = deepcopy(data["records"][r.ANCHOR])
    b[0][16] = 0
    with pytest.raises(ValueError, match="lost trial"):
        r.recover(b)
    b = deepcopy(data["records"][r.ANCHOR])
    b[0][1] += 100
    with pytest.raises(ValueError, match="inconsistent"):
        r.recover(b)
    d = load("ports")["banks"][r.ANCHOR]
    d["XXY"][4] = 0
    with pytest.raises(ValueError, match="lost pointer"):
        v.signs(d)


def test_simultaneous_detector(monkeypatch):
    bank = load("reports")["records"]["0/3/3"]
    direction = load("simultaneous")["0/3/3"]
    solve = np.linalg.eigh

    def rotate(matrix):
        values, vectors = solve(matrix)
        vectors[:, :2] = vectors[:, :2] @ np.array([[1, 1], [-1, 1]]) / np.sqrt(2)
        return values, vectors

    monkeypatch.setattr(np.linalg, "eigh", rotate)
    assert r.select(bank, direction) == direction
    # A normalized detector on a resolved direction must fail the same check.
    with pytest.raises(AssertionError):
        r.select(bank, [[0, 0], [100000, 0]] + [[0, 0]] * 6)
