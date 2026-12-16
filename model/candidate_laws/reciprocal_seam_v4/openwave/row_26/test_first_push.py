"""Native receipts, exact two-tag walks, and an independent return prediction."""

from itertools import product
import json

import numpy as np

from . import first_push as p
from ..row_27 import material_ping as ping


def test_wiring_moments_and_receipts():
    old = json.loads(p.OUT.read_text())
    now = p.report()
    assert old["E"] == list(p.E) == list(ping.E)
    assert old["D"] == list(p.D) == list(ping.D)
    assert old["fixed"] == now["fixed"] == sorted(ping.exterior())
    assert old["priorities"] == [[14, 23, 22, 26, 25, 33, 31, 32, 29, 30], [14, 18, 17]]
    assert old["manifest"] == p.waves.step.PIN
    assert p.TAP[0].tolist() == [359, 360, 361] and p.TAP[1][0] == p.TAP[1][2] == 0
    e = old["signed_reference"][1]
    assert abs(e - p.AMPLITUDE**2 * p.N / 4) < 2e-10
    for a, b in zip(old["trials"], now["trials"], strict=True):
        for key in ("away", "blank", "live", "edge_rate"):
            np.testing.assert_allclose(a[key], b[key], rtol=0, atol=2e-14)
        np.testing.assert_allclose(
            a["calibration"]["pair_means"],
            b["calibration"]["pair_means"],
            atol=2e-14,
            rtol=0,
        )
        for t in a, b:
            assert abs(e * t["scale"] ** 2 - t["inferred"]["E"]) < 2e-10
            assert abs(t["edge_rate"] - t["inferred"]["p"]) < 1e-14
            assert abs(t["edge_rate"] - (1 - t["calibration"]["blank"]) / 2) < 1e-14


def walk(coeff, parity, n):
    """Sparse exact dyadic path sum. All amplitudes are exactly representable at these depths."""
    out = coeff
    for i in range(parity, n - 1, 2):
        new = {}
        for word, z in out.items():
            other = tuple(2 * i + 1 - j if j in (i, i + 1) else j for j in word)
            if word == other:
                new[word] = new.get(word, 0) + z
            else:
                new[word] = new.get(word, 0) + (1 - 1j) * z / 2
                new[other] = new.get(other, 0) + (1 + 1j) * z / 2
        out = new
    return out


def counts(words, n):
    raw = np.zeros(n)
    for key, z in words.items():
        raw[key[0]] += z.real**2 + z.imag**2
    return raw


def test_all_incoming_phases_by_exact_polarization():
    # Separated cells, post-A basis for arbitrary lower input. The tip has
    # probability 1 or 0 or is coherent with other left-side locations.
    for d, (L, R) in product(range(1, 10), [(1, 0), (0, 1), (1, 1), (1, 1j)]):
        start = 2 * d + 4
        n = start + 6
        x = start + 1 - 2 * d
        blank = {(start,): L, (start + 1,): R}
        for i in (0, 1, 1j):
            pulse = {x: 1, x - 1: i}
            y = {
                (addr[0], m): w * z
                for addr, w in blank.items()
                for m, z in pulse.items()
                if z
            }
            u = blank
            for step in range(1, d + 2):
                y, u = walk(y, step % 2, n), walk(u, step % 2, n)
                diff = counts(y, n) - (1 + abs(i) ** 2) * counts(u, n)
                expected = np.zeros(n)
                if step == d + 1:
                    size = (
                        (d - 1) * abs(L) ** 2
                        - 2 * ((0.5 - 0.5j) * L.conjugate() * R).real
                    ) / 4**d
                    k = start - d + 2
                    expected[k - 1 : k + 1] = [-size, size]
                np.testing.assert_array_equal(diff, expected)


def test_native_return_eliminates_source_and_probe_phase():
    # Only the adjacent separation and the tag count enter this forecast.
    for ray in ("+", "-", "i", "-i"):
        post = {"+": 1, "-": -1, "i": 1j, "-i": -1j}[ray]
        left, right = np.array([1, post]) / np.sqrt(2)
        a = (1 + 1j) / 2
        initial = a * np.array([left, right]) + a.conjugate() * np.array([right, left])
        shift = []
        for d in range(1, 5):
            trial = p.trial(8 - 2 * d, ray=ray)
            np.testing.assert_allclose(trial["away"][: d + 2], 0, atol=2e-14)
            shift.append(trial["away"][d + 2])
            delta = (np.array(trial["live"]) - np.array(trial["blank"]))[d + 2]
            expected = np.zeros(len(p.E))
            expected[9 - d : 11 - d] = [-shift[-1], shift[-1]]
            np.testing.assert_allclose(delta, expected, rtol=0, atol=2e-14)
        for d in (1, 2, 3):
            # Native tag replay including the variable lower amplitudes.
            s, x, y = ping.guide()
            origin = 9 - 2 * d
            v = (
                np.sqrt(ping.edge_rate())
                * np.isin(y, [origin - 1, origin])
                * (initial[0] * (x == 8) + initial[1] * (x == 9))
            )
            w = ping.run(s, v, 0, d + 1) * ((x == origin + d) & (y == origin + d - 1))
            ret = ping.run(s, w, d + 1, d - 1) * (y == origin)
            H = np.vdot(ret, ret).real
            assert abs(shift[d] - (shift[d - 1] + 2 ** (d - 2) * H) / 4) < 1e-14
            if ray == "+":
                saved = ping.trial(origin, 8)["visits"][d - 1]
                assert abs(saved["paired_return"] - H) < 2e-14


def test_no_pulse_when_both_names_are_the_same():
    # No odd-pulse derivative, no joint sign, no load. All positions still count.
    z = p.trial(0, scale=0.0)
    assert z["inferred"]["E"] == 0 and z["edge_rate"] == 0
    np.testing.assert_array_equal(z["live"], z["blank"])
