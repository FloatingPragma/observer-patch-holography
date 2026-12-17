"""Sharp two-bank sufficiency on six letters and a hidden phase with the same means."""

import json
from fractions import Fraction

import numpy as np

from . import blind_wait as b
from .test_material_rate import ORDER, PAIRS, SWAPS, delivered, turns


def test_every_letter_and_held_histories():
    source = json.loads(b.SOURCE.read_bytes())
    table = np.array(source["pair_tables_eighths"][:2]) / 8
    for seat in (8, 9):
        a, g = b.scores(seat)
        recovered = a[:, None] + np.einsum("nib,ibj->nj", g, table)
        np.testing.assert_allclose(recovered, b.m.survival(seat), rtol=0, atol=2e-14)
    report = b.report()
    assert report == json.loads(b.OUT.read_bytes())
    assert report["offers_per_inverse"] == 2**26
    assert report["offers_per_held_bank"] == 2**30
    for r in report["rows"]:
        direction = np.array([1, -1 if r["change"] == "load" else 1, 1])
        assert r["max_error"] < 0.000031
        assert r["max_joint_band"] < 0.000124
        assert max(r["joint_band"]) < 0.000146
        for key in ("held", "predicted"):
            assert np.all(direction * r[key] > r["joint_band"])


def cross(x, y):
    """Imaginary d,z overlap before division by the common squared norm."""
    return x[:, 0] @ y[:, 1] - y[:, 0] @ x[:, 1]


def test_same_pairs_and_mean_price():
    echo = b.m.probe.radii.echo
    code = echo.basis(echo.COMPLEMENT)
    for n in (0, 2, 4):
        setup = echo.coherent((0, 1)) + (0,) * n + (2,) * (4 - n)
        sig = 1 if n == 2 else -1
        np.testing.assert_allclose(
            echo.strip(setup)[:, 0],
            (code[:, 2] + sig * 1j * code[:, 0]) / np.sqrt(2),
            atol=1e-13,
            rtol=0,
        )

    # Keep H parked. Only the first eight sites participate.
    x = np.zeros((45, 2), dtype=object)
    for i, value in enumerate((1, -1, 0, 0, 1, 1)):
        x[PAIRS.index((i, 8)), i // 4] = value
    y = 0 * x
    numerator = 0
    words = json.loads(b.SOURCE.read_bytes())["words"]
    for n, j in enumerate(words["plus"] + [0, 2, 4, 6], 1):
        # Twice Im <d|(I-S_j)|z>, common denominator 2 * 4**(n-1).
        numerator = 4 * numerator + cross(x - x[SWAPS[j]], y - y[SWAPS[j]])
        x, y = turns(x, y, (j,))
        if n in (54, 58):
            assert numerator == 0
    for seq in words.values():
        u, v = turns(x, y, [j for j in reversed(seq) for _ in range(3)])
        for k in range(4):
            rows = [PAIRS.index((2 * k + j, 8)) for j in range(2)]
            assert cross(u[rows], v[rows]) == 0


def test_phase_flips_middle_wait_at_both_stations():
    for seat in (8, 9):
        x, y = delivered()
        base, shift = [], []
        for n in range(24):
            den = 2 * 4 ** (59 + 9 * n)
            mass = (x * x + y * y).sum(axis=0)
            base.append(
                [Fraction(mass @ ([a, a, 2 * (16 - a)] * 2), 64 * den) for a in (9, 7)]
            )
            shift.append(Fraction(7 * cross(x[:, [3, 5]], y[:, [3, 5]]), 32 * den))
            x, y = turns(x, y, ORDER)
            for j, pair in enumerate(PAIRS):
                if seat in pair:
                    x[j] = y[j] = 0
        assert shift[2] == (Fraction(7, 1024) if seat == 8 else Fraction(21, 8192))
        for n in b.m.STOPS:
            old = base[n][0] - base[n + 1][1]
            new = old + shift[n] + shift[n + 1]
            assert (old < 0) == (n == 19)
            assert new > Fraction(49, 10**6)
            if n == 19:
                assert round(10**8 * new) == (16037 if seat == 8 else 4958)
