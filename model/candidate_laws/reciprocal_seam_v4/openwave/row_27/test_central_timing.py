"""Integer survival budget and independent tests on all 729 three-colour words."""

from fractions import Fraction
import json

import numpy as np

from . import central_timing as c


DATA = json.loads(c.OUT.read_bytes())


def test_certified_rates():
    assert c.read() == DATA
    assert DATA["seventh"]["first"]["by_distance"] == [3528, 176, 328, 128]
    assert DATA["seventh"]["free"]["by_distance"] == [5768, 176, 328, 128]
    assert DATA["block_survival_upper"] * 10 < c.UNIT
    assert Fraction(2 * c.BLOCK * 10, 9 * 10**8) < Fraction(3, 10**6)
    a, b = (DATA["trials"][name] for name in ("even", "odd"))
    for row in (a, b):
        u, v = row["plain"], row["phase_on_miss_7"]
        assert u["first_and_cumulative"][:5] == v["first_and_cumulative"][:5]
        for meter in (u, v):
            expected = 1 + 2 * c.LIMIT * meter["random_check_survival"] / DATA["launch"]
            assert abs(expected - meter["capped_mean_given_emission"] / c.UNIT) < 2e-9
    assert (
        a["plain"]["first_and_cumulative"][-2][2]
        - b["plain"]["first_and_cumulative"][-2][2]
        > 40 * 10**9
    )
    assert (
        b["plain"]["first_and_cumulative"][-1][2]
        - a["plain"]["first_and_cumulative"][-1][2]
        > 44 * 10**8
    )
    diffs = [
        (b[k]["capped_mean_given_emission"] - a[k]["capped_mean_given_emission"])
        / c.UNIT
        for k in a
    ]
    assert diffs[0] > 0.77673 and diffs[1] < -0.49199


def test_independent_full_inventory():
    # Directly swap colour 1 with the absent colour 3 at 288. Earlier which-site
    # records are absent. Keep each three-column parity ensemble unnormalized.
    grid = np.arange(729).reshape((3,) * 6)
    flip = grid[[2, 1, 0]].ravel()
    initial = np.zeros((729, 6), complex)
    ids = 3 ** np.arange(5, -1, -1)
    for j in range(3):
        initial[ids[j], j] = initial[ids[5 - j], j] = 1
        initial[ids[j], j + 3] = 1
        initial[ids[5 - j], j + 3] = -1
    y = initial[flip] / np.sqrt(6)
    launch = grid[2].ravel()
    assert np.allclose((abs(y[launch]) ** 2).sum(0).reshape(2, 3).sum(1), 5 / 6)
    hit = grid[..., 2].ravel()
    marker = grid[..., 1].ravel()
    permutations = [grid.swapaxes(k, k + 1).ravel() for k in range(5)]
    # Include the failed launch amplitudes. Blank and broken link controls
    # must stay dark, even though a marker exists before the send.
    bank = np.hstack([y, y, y, initial / np.sqrt(6), y])
    rows = [[], []]
    for count in range(1, max(c.STOPS) + 1):
        for j in range(1 - count % 2, 5, 2):
            stop = 24 if j == 2 else 30
            bank[:, :stop] = (bank[:, :stop] + 1j * bank[permutations[j], :stop]) / (
                1 + 1j
            )
        assert np.linalg.norm(bank[hit, 18:]) < 1e-13
        if count == 7:
            expected = np.array([737, 705]) / 3072
            assert np.allclose(
                (abs(bank[hit, 12:18]) ** 2).sum(0).reshape(2, 3).sum(1), expected
            )
        if count % 2 == 0:
            continue
        rate = (abs(bank[hit, :12]) ** 2).sum(0).reshape(2, 2, 3).sum(2)
        bank[hit, :12] = 0
        if count == 7:
            bank[marker, 6:12] *= 1j
        for j in range(2):
            rows[j].append(rate[j])
    for j, label in enumerate(("plain", "phase_on_miss_7")):
        cum = np.cumsum(rows[j], axis=0)
        for k, name in enumerate(("even", "odd")):
            record = DATA["trials"][name][label]
            for count, hit, all_hits in record["first_and_cumulative"]:
                index = count // 2
                assert abs(rows[j][index][k] - hit / c.UNIT) < 1e-11
                assert abs(cum[index, k] - all_hits / c.UNIT) < 1e-11
