"""Directly evolve through CD with four dephasings and a fresh quiet D."""

import json
from itertools import product

import numpy as np

from . import rim_receivers as x

r = x.r


def test_instruments():
    d = r.words()[:, 3]
    for cut in (1, 6):
        u = r.step(r.initial(), 1, cut)
        marked = (r.words()[:, [2, 3, 6]] == 1).sum(1)
        a = r.step(u * ((-1) ** marked)[:, None, None], cut, 11)

        def finish(v):
            return r.read(r.step(v, 11, 12), site=3)

        twirl = (
            sum(
                finish(a * np.array([1, i, j])[d, None, None])
                for i, j in product((1, -1), repeat=2)
            )
            / 4
        )
        reset = 0
        for label in range(3):
            w = r.words()[d == label].copy()
            w[:, 3] = 0
            fresh = np.zeros_like(a)
            fresh[r.indices(w)] = a[d == label]
            reset += finish(fresh)
        c, phase = x.readings(a)
        for actual, expected in ((twirl, phase), (reset, c / 2)):
            # The launch stocks use real symmetric mixtures.
            delta = actual - expected
            assert np.max(abs(delta + delta.swapaxes(1, 2))) < 1e-13


def test_receipt_and_single_flip_forecast():
    report = x.report()
    saved = json.loads(x.OUT.read_text())
    assert saved["manifest_sha256"] == report["manifest_sha256"]
    for case, stored in zip(report["receivers"], saved["receivers"], strict=True):
        cut = case["phase_cut"]
        raw = r.counts(cut, 11)
        for row, prior in zip(case["panels"], stored["panels"], strict=True):
            assert row["odd"] == prior["odd"]
            for key in row.keys() - {"odd"}:
                np.testing.assert_allclose(row[key], prior[key], atol=1e-12, rtol=0)
            ref = r.result(raw, row["odd"])
            assert row["c11_nonadditivity"] < 1e-13 and ref["sum_defect"] < 1e-13
            np.testing.assert_allclose(
                row["self_reset"], ref["self_squares"], atol=1e-12
            )
            if row["odd"] is None:
                assert max(map(abs, row["self_twirl"])) < 3e-12


def test_negative_and_positive_offsets_are_resolved():
    rows = x.compare(6)["panels"]
    for p in (1 / 6, 1 / 2):
        row = rows[x.ODD.index(p)]
        c = row["idle_C"][1]
        for name in ("twirl", "reset"):
            d = row["idle_D"][1] if name == "twirl" else c / 2
            q = row["self_" + name][1]
            assert q < -0.06 if p == 1 / 6 and name == "twirl" else q > 0.07
            eps = 1e-6
            assert c > eps and d > eps
            err = (
                8 * eps * (5 + abs(1 - q / 8) * (c + d + eps)) / ((c - eps) * (d - eps))
            )
            assert err < 0.01
    # Contrast of two marks, both marks separately and neither, at bare C12.
    signs, bank = x.masks(6)
    subset = bank[x.ODD.index(1 / 6), 2, 3, (signs[:, 5:] == 1).all(axis=1)]
    assert subset[0] - subset[2] - subset[4] + subset[6] > 0.0157
