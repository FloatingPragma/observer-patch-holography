"""Independent charge propagator, interval recovery and exact transport algebra."""

import json
from math import cos, sin

import numpy as np

from . import clock as c


def oracle(edge, sign, field=True):
    """Two-by-two exponential on the mobile charge and the isolated spectator phase."""
    k = c.K
    e = np.array([1, 4, 5]) * int(field) / 108
    lo, hi = e[edge : edge + 2]
    d = (lo - hi) / 2
    t = np.hypot(k, d)
    matrix = np.diag(np.exp(-1j * e))
    matrix[2 * (1 - edge), 2 * (1 - edge)] *= np.exp(-1j * k * (1 - sign))
    matrix[edge : edge + 2, edge : edge + 2] = np.exp(-1j * (k + (lo + hi) / 2)) * (
        cos(t) * np.eye(2) - 1j * sin(t) / t * np.array([[d, -k], [-k, -d]])
    )
    return matrix


def test_calibrated_gaps_and_next_reading():
    d = json.loads((c.HERE / "receipt.json").read_text())
    for name, sign in (("even", 1), ("odd", -1)):
        m = d["clock"][name]
        u = oracle(1, sign) @ oracle(0, sign)
        for colour in (1, 2, 3):
            sec, frames, _ = c.model(colour)
            b = frames[int(sign < 0)]
            for j in range(3):
                c.close(sec.evolve(2, b[:, j]), b @ u[:, j])
        phases = np.angle(np.linalg.eigvals(u))
        gaps = sorted(
            np.arccos(np.cos(np.subtract.outer(phases, phases)[np.triu_indices(3, 1)]))
        )
        for a, (l, h) in zip(gaps, m["angles"], strict=True):
            assert l < a < h
        for n, hits in zip(d["stops"], m["hits"], strict=True):
            assert (
                abs(abs(np.linalg.matrix_power(u, n)[1, 1]) ** 2 - hits / c.N) < c.ERROR
            )
        x, e = m["forecast7"]
        h, r = m["held7"]
        assert abs(x - h) < e + r
    even = d["clock"]["even"]["angles"]
    odd = d["clock"]["odd"]["angles"]
    assert even[0][1] < odd[0][0] and odd[1][1] < even[1][0]
    assert d["clock"]["even"]["forecast7"][0] - d["clock"]["odd"]["forecast7"][0] > 0.02


def test_parity_and_field_controls():
    sec, frames, is_h = c.model()
    for site in (0, 1, 2):
        words = [i for i, w in enumerate(sec.words) if w[site] == 1]
        assert len(words) == 2
    starts = np.stack([m[:, 1] for m in frames], axis=1)
    for layer in range(2):
        g = sec._generator([layer])
        c.close(starts.conj().T @ g @ starts, (4 / 108 + c.K) * np.eye(2))
    # Distinct sharp seats and the two conjugate currents give the same odd fraction.
    charge = sec.launch()
    other = starts[:, 0] * np.sqrt(2) - charge
    same = c.Sector(c.CLOCK, {c.T: 4, c.H: 1, c.Y: 4}, [-2, 0])
    for n in (1, 2, 7, 110):
        expected = []
        for sign in (1, -1):
            u = oracle(1, sign) @ oracle(0, sign)
            expected.append(abs(np.linalg.matrix_power(u, n)[1, 1]) ** 2)
        c.close(abs(same.evolve(2 * n)[0]) ** 2, expected[0])
        for v in (
            charge,
            other,
            (charge + 1j * other) / np.sqrt(2),
            (charge - 1j * other) / np.sqrt(2),
        ):
            c.close((abs(sec.evolve(2 * n, v)[is_h]) ** 2).sum(), np.mean(expected))
        even, odd = [oracle(1, s, False) @ oracle(0, s, False) for s in (1, -1)]
        c.close(
            abs(np.linalg.matrix_power(even, n)), abs(np.linalg.matrix_power(odd, n))
        )


def test_exact_delivery():
    """Integers for active T amplitudes and 54+2 exchange actions. Divide columns by sqrt(2)."""
    pairs = ((0, 1), (1, 2), (2, 3), (3, 4), (4, 5), (3, 6), (6, 7))
    initial = np.zeros((8, 3), dtype=object)
    initial[0, 0] = initial[2, 1] = initial[4, 2] = initial[5, 2] = 1
    initial[1, 0] = initial[3, 1] = -1
    a, b = initial.copy(), initial * 0
    scale = 1
    real = imag = 0
    for layer in [*((k,) for k in c.radii.BALANCED["centre"]), (0, 2), (4, 6)]:
        x, y = 2 * a, 2 * b
        for k in layer:
            i, j = pairs[k]
            h, t = a[i] - a[j], b[i] - b[j]
            real += np.outer(h, h) + np.outer(t, t)
            imag += np.outer(h, t) - np.outer(t, h)
            x[i], x[j] = a[i] + a[j] + t, a[i] + a[j] - t
            y[i], y[j] = b[i] + b[j] - h, b[i] + b[j] + h
        scale *= 2
        real *= 4
        imag *= 4
        a, b = x, y
    denom = 2 * scale**2
    assert np.array_equal(
        real, denom * np.array([[19, 1, -1], [1, 19, 2], [-1, 2, 5]], dtype=object)
    )
    assert np.array_equal(
        imag, denom * np.array([[0, 1, -2], [-1, 0, -1], [2, 1, 0]], dtype=object)
    )
    assert list(a[7]) == [0, -scale // 2, 0] and list(b[7]) == [scale // 2, 0, 0]


def test_source_transfer():
    data = c.run()
    c.experiment.replay(data, json.loads((c.HERE / "receipt.json").read_text()))
    for k in ("erased", "closed_TH"):
        x, y = data["controls"][k]
        assert abs(x - y) < 2 * c.N * c.ERROR
    for name, r in data["equal"].items():
        for reader in ("parity", "original"):
            x, dx = r[reader]["forecast"]
            y, dy = r[reader]["held"]
            assert abs(x - y) < dx + dy
            if name == "independent_0":
                assert abs(y) < dy
            else:
                assert (y if reader == "parity" else -y) > dy
    a, b = data["energy_control"]
    assert (a["hits"] - b["hits"]) / c.N > 0.038
    assert abs(a["marked"] - b["marked"]) / c.N < 2 * c.ERROR


def test_paired_mark_entropy():
    original = json.loads((c.HERE.parent / "matter/equal.json").read_text())
    for bank, index in (("sharp", 0), ("sharp", 10), ("independent", 0)):
        frame = original["banks"][bank]["frames"][index]
        m = np.asarray(frame["joint"]).sum(axis=(0, 1)) / original["n"]
        trial = []
        for j in (0, 1):
            d, b = m[j] + m[2], m[j + 3] + m[5]
            raw = np.array([d, b, 1 - d - b])
            trial.append(-(raw @ np.log2(raw)))
        # Direct plug-in entropy agrees on the receipt with the efficient
        # signed-incidence estimator. Only the population identity is exact.
        assert abs(trial[0] - trial[1] - frame["raw"][0]) < 1e-9
        for p in (0.5, 0.5 + frame["raw"][0] / 2):

            def entropy(x):
                return -x * np.log2(x / 2) - (1 - x) * np.log2(1 - x)

            c.close(entropy(p) - entropy(1 - p), 2 * p - 1)
