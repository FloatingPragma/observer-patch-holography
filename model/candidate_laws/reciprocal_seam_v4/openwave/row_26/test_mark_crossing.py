"""Direct word control, all input columns and reconstruction from signed readings."""

import json
from math import pi
import numpy as np
import pytest

from . import mark_crossing as m


def test_two_mark_full_evolution():
    # Both positions advance by the ordinary turn, with no trajectory selected.
    n, size, sender = 24, 6, 8
    for phase in (1, -1):
        single = np.zeros((n, size), complex)
        single[sender + 1 : sender + size + 1] = np.eye(size)
        pair = np.zeros((n, n, size), complex)
        pair[:, sender, :] = single
        for d in range(1, 8):
            perm = np.arange(n)
            for j in range((d - 1) % 2, n - 1, 2):
                perm[j : j + 2] = [j + 1, j]
                # A matching is a product of gates, not a single global swap.
                spin = np.arange(n)
                spin[j : j + 2] = [j + 1, j]
                pair = m.A * pair + m.C * pair[spin][:, spin]
                pair[j, j + 1] *= phase
                pair[j + 1, j] *= phase
            single = m.A * single + m.C * single[perm]
            hit = pair[:, sender + d]
            assert np.count_nonzero(pair[:, sender + d + 1 :]) == 0
            np.testing.assert_allclose(
                hit.conj().T @ hit, np.eye(size) / 2**d, atol=1e-14
            )
            raw = single.conj().T @ hit
            pilots, _ = m.fronts(size, d, phase)
            np.testing.assert_allclose(raw, m.C**d * pilots[0], atol=1e-14)


def test_bidirectional_completion_on_all_inputs():
    for size in (2, 10, 20):
        x = np.pad(np.eye(size, dtype=complex), ((5, 5), (0, 0)))
        for offset in (1, 0):
            pairs = x[offset : len(x) - offset].reshape(-1, 2, size)
            pairs[:] = m.C * pairs + m.A * pairs[:, ::-1]
        for d in (1, 2, 5, 16, 25):
            actual = m.combine(size, *m.fronts(size, d))
            np.testing.assert_allclose(actual, x[5:-5], atol=5e-14, rtol=0)


def test_reconstruct_using_only_terminal_contrasts():
    saved = json.loads(m.OUT.read_text())["trials"]
    for row, ref in zip(m.report()["trials"], saved, strict=True):
        for k in ("front_only", "corrected", "independently_weighed"):
            assert row[k] == pytest.approx(ref[k], abs=1e-8)
        if row["contact_phase"] == 1:
            assert row["corrected"] == pytest.approx(
                row["independently_weighed"], abs=1e-8
            )
        else:
            assert row["corrected"] < -27 < 0 < row["independently_weighed"]
        gain = m.C ** row["wait"]

        def total(key):
            return sum(complex(*v) for v in row[key])

        singles = (total("single_E") + total("single_D")) / gain
        joints = total("joint") / gain**2
        for key in ("front_only", "corrected"):
            if key == "corrected":
                singles += total("edge_single")
                joints += total("edge_mixed") / gain + total("edge_joint")
            value = -1 + 1j * singles / (1 + 1j) + joints / (1 + 1j) ** 2
            assert row["n"] * value.imag / row["empty"] == pytest.approx(
                row[key], abs=1e-8
            )
    assert abs(saved[1]["front_only"] - saved[1]["corrected"]) < 0.00027
    assert abs(saved[3]["front_only"] - saved[3]["corrected"]) < 0.000002


def test_translations_with_fixed_tap_origin():
    N = 960
    costs = []
    sign = m.dark.marks
    for shift in (-1 / 32, 1 / 32):
        stops, record = sign.trials(m.WIDTH, N, shift)
        power = sign.read(N, record["blank_chance"], record["agree"])
        costs.append(pi / N * (power @ (sign.ORIGIN + stops / N)))
        idx, g = sign.shape(m.WIDTH, N, shift)
        base, plain = sign.shape(m.WIDTH, N)
        np.testing.assert_array_equal(g, plain)
        np.testing.assert_array_equal(idx - round(N * shift), base)
    assert costs[1] / costs[0] == pytest.approx(17 / 15, abs=1e-10)
