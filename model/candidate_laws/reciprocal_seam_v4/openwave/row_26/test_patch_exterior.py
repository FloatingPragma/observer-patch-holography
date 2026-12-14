"""Whole branch traces from unnormalized integer gates and a held-out support control."""

from itertools import product
import json

import numpy as np
import sympy as sp

from . import patch_exterior as m


def test_exact_return_coefficients():
    # No spectral approximations or launch weights. Columns are permutations.
    grid = np.arange(27).reshape(3, 3, 3)
    eye = sp.eye(27)
    a, b = [eye[grid.swapaxes(i, i + 1).ravel().tolist(), :] for i in (1, 0)]
    c = a * b * a
    sym = (eye + a + b + c + a * b + b * a) / 6
    odd = (eye - a - b - c + a * b + b * a) / 6
    mixed = eye - odd - sym
    q = (7 * eye - 3 * a - 3 * b - c - sp.I * (b * a - a * b)) / 14
    sweep = (eye + sp.I * b) * (eye + sp.I * a) / 2
    assert mixed.trace() == 16 and (q * mixed).trace() == 8
    for holder in (0, 2):
        # The common colour rotation permutes all three questions.
        pick = sp.diag(*[int(w[holder] == 1) for w in m.c.a.WORDS])
        u = eye
        for coefficients in (
            (3, -1, 0, 0, 4),
            (49, 30, -39, -30, 80),
            (181, 340, -231, -240, 320),
        ):
            u = sweep * u
            effect = 3 * pick * u.H * pick * u * pick
            r, p, h, k, n = coefficients
            assert sp.expand((effect * sym).trace()) * n == 10 * r
            assert sp.expand((effect * odd).trace()) * n == r + p + h + k
            assert sp.expand((effect * mixed).trace()) * n == 8 * (2 * r + p + 2 * h)
            assert sp.expand((effect * q * mixed).trace()) * n * 7 == 8 * (
                7 * (r + h) + 4 * p
            )


def test_receipt_and_precision():
    data = m.run()
    m.c.d.check(data, json.loads(m.OUT.read_bytes()))
    for i in (0, 1):
        ref, alt = (data[key][i] for key in ("reference", "same_pairs"))
        assert abs(ref["held_inner_odd"] - alt["held_inner_odd"]) < 1e-13
        assert abs(ref["remaining_entropy_slope"]) < 1e-13
        assert alt["remaining_entropy_slope"] < -0.13
        assert abs(np.diff(alt["exterior"]["gains"])[0]) > 0.60
        for row in (ref, alt):
            compare = row["exterior"]
            assert abs(compare["expected_repeat_two"] - row["held_repeat_2"]) < 1e-13
            for shifts in product((-1e-5, 1e-5), repeat=2):
                args = np.array(row["repeat_4_6"]) + shifts
                trial = m.exterior(*args)
                assert abs(trial["log_ratio"] - compare["log_ratio"]) < 0.0012
    assert 0 < data["near_count_residual"] < 0.000027
    assert 0.43 < data["bare_exclusion_residual"] < 0.44
    # Worst-case derivative of log weight over the two certified boxes.
    assert 0.5 * (2 * 6 / 0.51 + 24 / 0.22 + 18 / 0.19) * 1e-5 < 0.0012


def test_alternating_leak():
    f, *_ = m.c.d.setup(m.c.a.layer_matrices())
    trial = sum(m.c.d.branches(f)) / 3
    trial = 0.99 * trial + 0.01 * (m.c.a.IDENTITY - m.c.a.triple())
    for holder in (0, 2):
        two, four, six = m.repeats(trial, m.c.a.layer_matrices(), holder)
        gap = m.exterior(four, six)["expected_repeat_two"] - two
        assert abs(gap - 81 / 84400) < 1e-13
