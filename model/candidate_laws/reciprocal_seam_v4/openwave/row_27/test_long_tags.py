"""Replay the continuing records with full native gates and all twelve settings."""

import json

import numpy as np

from . import long_tags as m
from ...runner import check

DATA = json.loads(m.OUT.read_bytes())


def test_receipt_and_mark():
    check(m.run(), DATA)
    d = 2**20
    assert DATA["conditional_rim_ratio_lower"] == (d - 1) / d
    assert DATA["conditional_rim_ratio_upper"] == (d + 1) / d
    assert DATA["proper_clock_ratio"] is None
    assert [r["send"] for r in DATA["second"]] == [128, 2**14, d]
    for r in DATA["second"]:
        assert r["read"] == r["send"] + 3
        for label in ("after_tag", "after_blank"):
            row = r[label]
            for b in ("hit_and_match", "miss_and_match"):
                blank, tag = row[b]
                assert tag - blank > 0.05
            assert (
                abs(row["second_match"][-1][1] - row["without_first_read"][1]) > 0.004
            )


def test_native_powers():
    a = m.tag_intervals
    c = a.c
    gates = c.a.layer_matrices()
    branches = list(c.d.branches(c.d.setup(gates)[0]))
    weights = 0.99 * c.prepare()[1] + 0.01 * c.RANKS / 26
    pair = c.a.pair(sum(w * b for w, b in zip(weights, branches, strict=True)), 0)
    np.testing.assert_allclose(
        a.v.detect(pair, 0, gates), DATA["first_match"], rtol=0, atol=1e-13
    )
    # Retain both outcomes without restoring the control copy between pulses.
    for first, label in [(False, "after_blank"), (True, "after_tag")]:
        seeds = a.first(pair, gates, first)
        for row in DATA["second"]:
            # From 3 to 4 is B. Then apply full sweeps up to the next replacement.
            power = (
                np.linalg.matrix_power(gates[1] @ gates[0], (row["send"] - 4) // 2)
                @ gates[1]
            )
            h, n, u = [
                a.v.detect(c.a.pair(power @ seed @ power.conj().T, 0), 0, gates)
                for seed in seeds
            ]
            target = row[label]
            for left, right in [
                (h[-1], "hit_and_match"),
                (n[-1], "miss_and_match"),
                (h + n, "second_match"),
                (u[-1], "without_first_read"),
            ]:
                np.testing.assert_allclose(left, target[right], rtol=0, atol=2e-9)


def test_integer_recursion_on_every_input():
    # Clear a factor of four in each two-visit Heisenberg step.
    eye = np.eye(27, dtype=np.int64)
    idx = np.arange(27).reshape(3, 3, 3)
    a, b = [eye[idx.swapaxes(i, i + 1).ravel()] for i in (1, 0)]
    r, i = eye - b @ a, a + b
    x, y = eye - a, eye * 0
    rows = []
    for _ in range(4):
        rows.append((x, y))
        u, v = x @ r - y @ i, x @ i + y @ r
        x, y = r.T @ u + i.T @ v, r.T @ v - i.T @ u
    for x0, x1, x2, x3 in zip(*rows, strict=True):
        assert not (x3 - 5 * x2 + 20 * x1 - 64 * x0).any()
    for n in (0, 1, 2, 30, 193):
        c, s = m.rotation(n)
        assert c * c + 63 * s * s == 64**n


def test_oscillation_survives_the_first_record():
    src = json.loads(m.flat_strength.OUT.read_bytes())
    p = 3 - 4 * m.Fraction(str(src["repeat_at_16"]))
    h, miss, _ = m.seeds(p, True)
    _, a, b, c, d = [x + y for x, y in zip(h[:4], miss[:4], strict=True)] + [h[-1]]
    mean = m.Fraction(4 * a - b + 4 * c, 7 * d)
    x = m.Fraction(a, d) - mean
    y = 8 * (m.Fraction(b, d) - mean) - x
    centre = (5 + 3 * mean) / 12
    radius_sq = (x * x + y * y / 63) / 16
    assert (
        0
        < radius_sq
        < min(
            (centre - m.Fraction(4783, 10000)) ** 2,
            (m.Fraction(5004, 10000) - centre) ** 2,
        )
    )
    assert m.Fraction(4893, 10000) < centre < m.Fraction(4894, 10000)
