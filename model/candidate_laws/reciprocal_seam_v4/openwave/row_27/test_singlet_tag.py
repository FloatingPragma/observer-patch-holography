"""Exact response on every invariant input and literal determinant-word trials."""

from fractions import Fraction as F
import json
import numpy as np
import sympy as sp

from ... import charts
from . import singlet_tag as s


def test_one_ray_identity():
    def exchange(i, j):
        return sp.Matrix(
            np.eye(27, dtype=int)
            .reshape((3,) * 6)
            .swapaxes(i, j)
            .reshape(27, 27)
            .tolist()
        )

    x, y, z = exchange(0, 1), exchange(1, 2), exchange(0, 2)
    eye = sp.eye(27)
    phase = sp.kronecker_product(sp.diag(-1, 1, 1), sp.eye(9))
    read = sp.kronecker_product(sp.eye(9), sp.diag(1, 0, 0))
    turn = (eye + sp.I * y) * (eye + sp.I * x) / 2
    after = turn * phase
    cycle = (x * y + y * x) / 2
    effect = sp.Rational(11, 30) * eye - (x + y + z) / 20 + 3 * cycle / 20
    sym = (eye + x + y + z + 2 * cycle) / 6
    anti = (eye - x - y - z + 2 * cycle) / 6
    assert effect == 7 * eye / 24 + 3 * sym / 40 + 3 * anti / 8
    residual = (after.H * read * after - effect).expand()
    # The additional coefficient of sin(theta) in a partial pulse.
    probe = (eye - phase) / 2
    d = turn.H * read * turn
    odd = eye / 12 - (x + z) / 8 + sp.I * (x * y - y * x) / 16
    error = (sp.I * (d * probe - probe * d) - odd).expand()
    for perm in [eye, x, y, z, x * y, y * x]:
        assert (error * perm).trace() == 0
        assert (residual * perm).trace() == 0


def test_booked_flip():
    for k, p in enumerate(charts.booked_generators()[:, :3, :3]):
        kick = np.linalg.matrix_power(charts.pulse(k, np.pi / 6)[:3, :3], 6)
        np.testing.assert_allclose(kick, np.eye(3) - 2 * p, atol=2e-14, rtol=0)
        np.testing.assert_allclose(p @ p, p, atol=2e-14, rtol=0)
        np.testing.assert_allclose(p.trace(), 1, atol=2e-14, rtol=0)


def test_full_words():
    # Transform all 1680 words. The pulse takes columns out of the singlet,
    # so a 42 by 42 unitary for that pulse would not suffice.
    model = s.source
    w, words, _, _ = model.basis()
    inverse = sp.Matrix(w.T @ w).inv()
    base, drive, scale = model.preparation()
    data = s.report()
    assert json.loads(s.OUT.read_bytes()) == json.loads(json.dumps(data, default=str))
    codes = words @ 3 ** np.arange(8, -1, -1)
    for path, (_, last) in s.PATHS.items():
        record = data["records"][path]
        assert record["derivative"]["pair_sum"] == 0
        assert record["derivative"]["hit"] == F(
            {"DGH": 111, "HGI": -449, "FBA": -701}[path], 62720
        )
        sender, receiver = map(model.LABELS.index, path[::2])
        for pulse in [False, True]:
            a = w * (1 - 2 * pulse * (words[:, sender, None] == 0))
            b = np.zeros_like(a)
            for edge in model.VISITS[:last]:
                perm = words.copy()
                i, j = map(model.LABELS.index, edge)
                perm[:, [i, j]] = perm[:, [j, i]]
                swap = np.searchsorted(codes, perm @ 3 ** np.arange(8, -1, -1))
                a, b = a - b[swap], b + a[swap]
            keep = words[:, receiver] == 0
            a, b = a[keep], b[keep]
            real = inverse * sp.Matrix(a.T @ a + b.T @ b)
            imag = inverse * sp.Matrix(a.T @ b - b.T @ a)
            for source, key in [(base, "reference"), (drive, "derivative")]:
                ar, ai = map(sp.Matrix, source)
                read = F((real * ar - imag * ai).trace()) / (42 * scale * 2**last)
                expected = (
                    record[key]["hit"] if pulse else F(int(key == "reference"), 3)
                )
                if key == "reference":
                    assert abs(float(read) - expected) < 1e-14
                else:
                    assert read == expected


def test_one_booking_and_held_comparisons():
    model = s.source
    _, drive, _ = model.preparation()
    regions = json.loads(model.OUT.read_bytes())["regions"]
    records = s.report()["records"]
    for word, (prefix, _) in s.PATHS.items():
        x, y, z = [model.swap(edge) for edge in (word[:2], word[1:], word[::2])]
        a, b = drive
        for edge in model.VISITS[:prefix]:
            op = model.swap(edge)
            a, b = model.multiply(
                model.multiply((model.EYE, op), (a, b)), (model.EYE, -op)
            )
        assert model.read((a, b), x + z) == (0, 0)
        assert model.read((a, b), x @ y)[1] == 0
    for path, name in (("HGI", "GHI"), ("FBA", "BFA")):
        hit = records[path]["derivative"]["hit"]
        low, _, high = regions[name]["panels"]

        def delta(key):
            return 4 * (F(high[key]) - F(low[key]))

        assert hit == 3 * delta("all_same") / 2
        assert hit == -3 * delta("price_change_probability") / 10
        assert (
            abs(float(20 * hit / 9) * np.log(5 / 32) - regions[name]["edge_slope_nats"])
            < 1e-12
        )
