"""Independent controls for the chronology, tag factors and booked half exchanges."""

import json

import numpy as np
import pytest

from ..field import check
from . import bridge, placement


def test_receipt_and_distinguishing_controls():
    record = bridge.compare()
    assert json.loads(json.dumps(record)) == json.loads(
        (bridge.HERE / "proof.json").read_bytes()
    )
    assert record["complete_register_at"] == [3, 4, 4, 4, 3729, 3728, 3730]
    assert record["private_balls"]["active"] == 49
    assert record["charts"]["relative_roundtrips"] == 1680
    assert record["minimum_gap"] > 2 * 0.0029
    assert len({round(x, 7) for x in record["centre"]}) == 16
    for rows in record["outward_probability"].values():
        assert len(rows) == 14 and min(v - e for _, _, v, e, _ in rows) > 0.02598


def test_integer_windows_and_failure():
    _, _, _, arrivals, stops, _ = bridge.inputs()
    cert = placement.verify(arrivals, stops)
    # Count via receiver and stop instead of summing the arithmetic series by launch.
    total = 0
    for j, n in enumerate(stops):
        for u in range(1 + n):
            total += u
            for i, delay in enumerate(arrivals):
                if i != j:
                    total += max(0, min(stops[i] if i < 7 else 0, u - delay[j]) + 1)
    assert cert["comparable"] == total == 2911504821
    arrivals[-2][2] -= 1
    with pytest.raises(ValueError):
        placement.verify(arrivals, stops)


def test_half_exchange_and_mark():
    s = np.eye(2, dtype=complex)
    x = s[::-1]
    z = np.diag([1, -1])
    y = 1j * x @ z
    for count in [3, 5]:
        X = Z = s[:1, :1]
        for _ in range(count):
            X = np.kron(X, x)
            Z = np.kron(Z, z)
        assert np.array_equal(X @ Z, -Z @ X)
        assert np.array_equal(X @ X, Z @ Z)
    swap = sum(np.kron(a, a) for a in (s, x, y, z)) / 2
    assert np.array_equal(swap, np.eye(4)[[0, 2, 1, 3]])
    for tree in check.trees():
        tags, edges, _ = tree
        n = len(tags)
        I = np.eye(n)
        u = I
        for _, a, b in edges:
            S = I.copy()
            S[[a, b]] = S[[b, a]]
            u = (((1 - 1j) * I + (1 + 1j) * S) / 2) @ u
        assert np.array_equal(u, check.operation(tree))
        assert np.max(abs(u - check.physical(tree)[0])) < 1e-12
        P = np.diag(I[tags.index(1119)])
        rho = np.ones((n, n)) / n
        observed = P @ rho @ P + (I - P) @ rho @ (I - P)
        assert np.max(abs(observed - rho)) > 0
        assert np.array_equal(observed.diagonal(), rho.diagonal())
