"""Replay tags, blanks, and local price histograms on the full six-colour register."""

from fractions import Fraction as F
import json
from math import prod

import numpy as np

from . import triangle_light as tr
from ..row_26 import one_visit


def test_price_mean_and_histogram():
    u, w = tr.inputs()
    assert (tr.norm(u), tr.norm(w), np.vdot(u, w)) == (36, 108, 0)
    indices = np.arange(27).reshape(3, 3, 3)
    eye = np.eye(27)
    projectors = [(eye - eye[indices.swapaxes(j, j + 1).ravel()]) / 2 for j in (0, 1)]
    for a, b in (projectors, projectors[::-1]):
        gate = eye - (1 + 1j) * a
        q = a + 2 * gate.conj().T @ b @ gate
        for i in range(4):
            spectrum = []
            for t in (-1, 0, 1):
                y = (
                    (8 * u + t * w)
                    .reshape(3**i, 27, -1)
                    .transpose(1, 0, 2)
                    .reshape(27, -1)
                )
                moments = [
                    np.vdot(y, np.linalg.matrix_power(q, k) @ y).real / np.vdot(y, y)
                    for k in (1, 2, 3)
                ]
                assert moments[0] == (667 / 402 if t else 5 / 3)
                spectrum.append(moments)
            # Four ordered eigenvalues, including zero.
            np.testing.assert_array_equal(spectrum[0], spectrum[2])


def pass_rate(x, src, dst, order, ray):
    # Each column stores a discarded sender answer. Their probabilities add.
    y = np.moveaxis(
        np.moveaxis(x, src, -1)[None] * ray.reshape(3, 1, 1, 1, 1, 1, 1), 0, src
    )
    hits = []
    for j in order:
        for a in (1, 3) if j == "A" else (0, 2, 4):
            y = (y + 1j * y.swapaxes(a, a + 1)) / (1 + 1j)
        hit = ray.conj() @ np.moveaxis(y, dst, 0).reshape(3, -1)
        hits.append(np.vdot(hit, hit).real)
    np.testing.assert_allclose(hits[:-1], 1 / 3, rtol=0, atol=1e-13)
    return hits[-1]


def test_direct_all_rays_and_clocks():
    rows = json.loads(tr.OUT.read_bytes())
    assert rows == tr.receipt()
    u, w = tr.inputs()
    triangle = dict(zip(tr.TRIANGLE, ("B", "A", "AB", "B", "A", "BA"), strict=True))
    rectangle = {pair: ("BA" if pair[1] in "12" else "BAB") for pair in tr.RECTANGLE}
    for t, arm in rows["arms"].items():
        x = u + float(F(t)) * w
        x /= np.linalg.norm(x)
        for k, moves in [
            ("next_contact_triangle", triangle),
            ("B_start_rectangle", rectangle),
        ]:
            for key, order in moves.items():
                expected = 1 / 3 + 2 * float(F(arm[k][key])) / 3
                for basis in one_visit.bases():
                    for ray in basis.T:
                        rate = pass_rate(x, *map(int, key), order, ray)
                        assert abs(rate - expected) < 1e-13
                # An independent blank and a random detector always average to 1/3.


def test_gain_tests_and_finite_resolution():
    arms = json.loads(tr.OUT.read_bytes())["arms"]

    def ratio(row, keys):
        n = len(keys) // 2
        return prod(F(row[k]) for k in keys[:n]) / prod(F(row[k]) for k in keys[n:])

    assert [
        ratio(arms[t]["next_contact_triangle"], tr.TRIANGLE)
        for t in ("-1/8", "0", "1/8")
    ] == [F(223, 423), F(2, 3), F(319, 375)]
    for t, sign in (("-1/8", 1), ("1/8", -1)):
        row = arms[t]["B_start_rectangle"]
        assert min(abs(F(x)) for x in row.values()) > F(3, 1000)
        assert sign * ratio(row, tr.RECTANGLE) > 0

    # A reciprocal transfer with changing endpoint gains and fixed directed signs.
    measured = []
    for s in (1, 2):
        row = {
            k: (i + 2 * s) * (j + s + 3) * (i + j + s) * (-2 if k == "13" else 1)
            for k in tr.RECTANGLE
            for i, j in [tuple(map(int, k))]
        }
        measured.append(ratio(row, tr.RECTANGLE))
    assert measured == [-2, -2]
