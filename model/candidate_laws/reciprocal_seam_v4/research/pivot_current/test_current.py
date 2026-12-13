import json
from itertools import combinations
from math import sqrt
from pathlib import Path

import numpy as np
from .study import T, arrival, booked_generators, directions, report, span


def test_replay_and_menu():
    rows = report()
    assert rows == json.loads(Path(__file__).with_name("result.json").read_text())
    assert (rows["proper_maps"], rows["signed_lifts"]) == (60, 120)
    assert rows["common_all_counts"] == rows["left_zero"] == [12]
    assert rows["left_zero_two"] == [24]
    assert rows["left_zero_one"] == [24, 48, 51]
    assert rows["left_all_counts"] == [36, 49, 51]
    assert rows["colour_left_zero_one"] == [16, 33, 35]
    np.testing.assert_allclose(
        rows["left_return"]["addressed"], [0, (2 - sqrt(3)) / 4, 0], atol=1e-12, rtol=0
    )
    assert rows["left_return"]["common"] == [0, 0, 0]


def test_current_and_fixed_line():
    ports = booked_generators()
    y = np.diag([2, 2, 2, -3, -3])
    np.testing.assert_allclose(ports.sum(0), 2 * y, atol=1e-13)
    np.testing.assert_allclose(ports @ y, y @ ports, atol=1e-13)
    assert np.min(np.linalg.eigvalsh(np.einsum("aij,bji->ab", ports, ports))) > 1e-6
    brackets = np.array([1j * (x @ z - z @ x) for x, z in combinations(ports, 2)])
    assert len(brackets) == 66 and len(span(brackets)) == 11
    assert len(span(np.concatenate((ports, brackets)))) == 12


def test_code_and_address_operators():
    # A coherent middle label also factors when it starts occupied.
    for m in range(1, 6):
        step = arrival(m)
        np.testing.assert_array_equal(step @ step, np.kron([[0, 1], [1, 0]], np.eye(5)))
        for g in directions([0], common=True):
            np.testing.assert_allclose(step @ g, g @ step, atol=1e-13)
    p = np.diag([1.0, 0])
    r = T.conj().T @ p @ T
    j = 1j * (p @ r - r @ p)
    assert len(span(np.array([p, r, j, 1j * (j @ p - p @ j)]))) == 4
