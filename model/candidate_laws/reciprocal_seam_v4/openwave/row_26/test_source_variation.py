"""Test the bare action, tagged detector and colour entropy independently."""

from fractions import Fraction as F
from itertools import product
import json

import numpy as np

from . import class_screen
from . import source_variation as v


def test_all_invariant_inputs_including_complex_cycles():
    # The logical comparison concerns the untagged register on separate copies.
    words = list(product(range(3), repeat=3))
    binary, trit = zip(*(class_screen.score(w) for w in words), strict=True)
    plus = v.four_effect(1j, -1j)
    minus = v.four_effect(-1j, 1j)
    for row in v.BASIS:
        b = sum(w * int(x) for w, x in zip(binary, row.diagonal(), strict=True))
        c = sum(w * int(x) for w, x in zip(trit, row.diagonal(), strict=True))
        assert 6 * b == np.trace(row @ (3 * v.ONE + sum(v.BASIS[1:4])))
        assert 24 * c == np.trace(row @ (8 * v.ONE + 3 * (plus - minus)))
        assert 24 * c == np.trace(row @ (6 * plus + 3 * v.SECOND - v.ONE))
    # A sharp non-invariant word has no right to the averaged identity.
    assert plus[0, 0] == minus[0, 0] == 0 and trit[0] == 0


def test_tagged_sweep_on_the_actual_drives():
    rec = json.loads(v.OUT.read_text())
    assert rec == json.loads(json.dumps(v.report(), default=str))
    assert rec["four_plus"] == [36, 12, 0, 12, -4, -4]
    assert rec["four_minus"] == [36, 12, 0, 12, 4, 4]
    # The tags leave the 42-column singlet. Keep all 1680 colour words in flight.
    n = v.sources.n
    columns, words, *_ = n.basis()
    frame = np.linalg.qr(columns)[0]
    power = 3 ** np.arange(8, -1, -1)
    permutations = {}
    f = frame.astype(complex)
    for edge in n.VISITS:
        i, j = map(n.LABELS.index, edge)
        swapped = words.copy()
        swapped[:, [i, j]] = words[:, [j, i]]
        rows = np.searchsorted(words @ power, swapped @ power)
        f = (f + 1j * f[rows]) / (1 + 1j)
        permutations[edge] = rows
    sweep = frame.T @ f
    directions = []
    for mode in (sweep, sweep @ sweep @ sweep):
        d = (mode + mode.conj().T) / 2
        directions.append((d - d.trace() * np.eye(42) / 42) / 42)
    prior = json.loads(v.sources.OUT.read_bytes())
    for group, (sender, _, receiver), edge in zip(
        n.REGIONS, rec["paths"], ("GI", "AB"), strict=True
    ):
        left, right = [words[:, n.LABELS.index(s)] == 2 for s in (sender, receiver)]
        for i, (a, b) in enumerate(((1j, -1j), (-1j, 1j), (1j, 1), (1j, 1j))):
            amplitudes = frame * (a**left * b**right)[:, None]
            for contact in n.VISITS:
                perm = permutations[contact]
                amplitudes = (amplitudes + 1j * amplitudes[perm]) / (1 + 1j)
                if contact == edge:
                    break
            odd = (amplitudes - amplitudes[perm]) / 2
            effect = odd.conj().T @ odd
            for trial in rec["trials"]:
                if trial["region"] != group:
                    continue
                arm = prior["trials"][trial["setting"]]
                coeff = [float(F(x)) for x in arm["Y1_Y3"]]
                delta = sum(c * d for c, d in zip(coeff, directions, strict=True)) / 8
                low, high = map(F, trial["low_high"][i])
                np.testing.assert_allclose(
                    np.trace(effect @ delta), float(high - low), rtol=0, atol=3e-15
                )
                if i == 0:
                    assert high - low == -F(
                        arm["high_minus_low"]["remote_flip_pass"][
                            n.REGIONS.index(group)
                        ]
                    )
                if i >= 2:
                    assert low == high == F(1, 3)


def test_untagged_any_depth_determinant_and_log_slopes():
    # Orthogonal mixed block from the three positions of a single mark.
    q = np.array([[1, 1], [-1, 1], [0, -2]]) / np.sqrt([2, 6])
    u = np.eye(2, dtype=complex)
    cost = 0.0
    for step in range(11):
        i = step % 3
        trans = np.eye(3)
        j = (i + 1) % 3
        trans[[i, j]] = trans[[j, i]]
        odd = (np.eye(2) - q.T @ trans @ q) / 2
        angle = (step - 3) * 0.37
        cost += angle
        u = (np.eye(2) + (np.exp(-1j * angle) - 1) * odd) @ u
        np.testing.assert_allclose(
            np.linalg.det(u), np.exp(-1j * cost), atol=2e-14, rtol=0
        )
    # Compare with the same product followed by a central phase.
    # A separately supplied phase on only the mixed sector breaks the relation.
    assert abs(np.linalg.det(1j * u) - np.exp(-1j * cost)) > 1.99


def test_all_tag_angles_and_reading_the_first_parity():
    # Recover every Laurent coefficient. A tag occurs at most once on each
    # side of the probability so each exponent runs from -1 through +1.
    eye, x, y = v.ONE, v.FIRST, v.SECOND
    deriv120 = 10 * eye - 3 * sum(v.BASIS) - 15 * (sum(v.BASIS) - 2 * sum(v.BASIS[1:4]))
    words = np.array(list(product(range(3), repeat=3)))
    exponents = (words[:, [0, 2]] == 2).astype(int)
    delta = exponents[:, None, :] - exponents[None, :, :]
    probe = (eye - 1j * x) @ (eye - y) @ (eye + 1j * x)
    read_first = 2 * eye - y - x @ y @ x
    modes = {(1, 0): 1, (0, -1): 1, (-1, 1): 1}
    for i, j in product(range(-1, 2), repeat=2):
        mask = (delta == (i, j)).all(axis=2)
        density = deriv120 * mask
        assert np.trace(read_first @ density) == 0
        assert np.trace(probe @ density) == -36j * (
            modes.get((i, j), 0) - modes.get((-i, -j), 0)
        )
    angles = np.arange(12) * np.pi / 6
    grid = np.array([v.response(i, j) for i, j in product(angles, repeat=2)])
    np.testing.assert_allclose(
        np.max(abs(grid)), 9 * np.sqrt(3) / 40, rtol=0, atol=2e-15
    )
