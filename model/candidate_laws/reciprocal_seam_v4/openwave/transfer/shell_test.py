"""Independent recorded probability decoder and staggered centre-of-sign tests."""

from itertools import combinations
import json
from math import atan, atan2, cos, sin

import numpy as np

from . import shell


def test_different_launches_same_decoder():
    frozen = json.loads((shell.HERE / "shell.json").read_bytes())
    shell.check(shell.read(), frozen)
    for group in frozen["groups"]:
        n = group["uppers"]
        assert abs(group["rest_gap"] - 4 * atan(1 / n)) < 1e-10
        for r in group["moving"]:
            for key in ("launch", "beat"):
                m = r[key]
                assert abs(m["mass"] - n) < 1e-10
                assert abs(m["speed"] * r["sweeps_per_cell"] - 1) < 1e-10
            z = complex(*r["low"]["shift"])
            p = np.angle(z) / 2
            lo, hi = [complex(*r[name]["one"]) for name in ("low", "high")]
            # The observed one-sweep phase identifies the branch and its product
            # with the other branch, a separate prediction at each speed.
            gap = group["rest_gap"]
            assert abs(lo * hi - np.exp(-1j * gap)) < 1e-10
            canonical = gap / 2 - 2 * atan2(cos(p), np.hypot(n, sin(p)))
            assert abs(lo - np.exp(-1j * canonical)) < 1e-10
            wrong = shell.beat_meter(z, lo, hi * np.exp(0.05j))
            assert abs(wrong["mass"] - n) > 0.01
    assert all(
        abs(r["chart_phase"]) < 1e-9 < r["observed_phase"]
        for r in frozen["comparisons"]
    )


def test_centroid_on_arbitrary_coherent_launches():
    # Full matrix identity on the protected input subspace, including off-diagonal
    # coherences. No Bloch, bound-state or narrow-packet assumption.
    width = 12
    for n in (1, 2, 3):
        words = list(combinations(range(width), n))
        ix = {x: i for i, x in enumerate(words)}
        project = np.eye(len(words), dtype=complex)[
            :, [k for k, x in enumerate(words) if min(x) >= 4 and max(x) < width - 4]
        ]
        moves = [[ix[shell.swapped(x, j)] for x in words] for j in range(width - 1)]

        def gate(v, j):
            return ((1 - 1j) * v + (1 + 1j) * v[moves[j]]) / 2

        def density_moments(v, parity):
            def density(i, j):
                first = v - v[moves[i]]
                u = gate(v, i)
                second = u - u[moves[j]]
                return first.conj().T @ first / 2 + second.conj().T @ second

            parts = [
                density(j, j + 1) if j % 2 == parity else density(j + 1, j)
                for j in range(width - 2)
            ]
            return (
                sum(parts[parity::2]),
                sum(parts[1 - parity :: 2]),
                sum((j + 1) * d for j, d in enumerate(parts)),
            )

        v = project.copy()
        e, o, m = density_moments(v, 0)
        assert np.linalg.norm(e - o) > 1
        for parity in (0, 1):
            for j in range(parity, width - 1, 2):
                v = gate(v, j)
            a, b, z = density_moments(v, 1 - parity)
            for residual in (a - e, b - o, z - m - (parity + 1) * (e - o)):
                assert np.linalg.norm(residual) < 1e-10
        assert np.allclose(v, shell.inertia.sweep(project, words, width))


def test_gain_only_reference_and_clock_control():
    frozen = json.loads((shell.HERE / "shell.json").read_bytes())
    for g in frozen["groups"]:
        for case in g["moving"]:
            r = case["low"]
            lo = complex(*r["one"])
            plus, minus = r["even"], r["odd"]
            m = shell.gain_meter(plus, minus, lo)
            assert abs(m["predicted_rest_gap"] - g["rest_gap"]) < 1e-10
            assert abs(m["inertia"] - g["uppers"]) < 1e-10
            # Count two aligned sweeps as one, while retaining the one-sweep speed.
            wrong = shell.gain_meter(plus, minus, lo**2)
            assert abs(wrong["inertia"] - g["uppers"]) > 0.1
    assert 31.61589 < frozen["protected_packet"]["shift"] < 31.61590


def test_bank_from_raw_fringes_without_mode_coefficients():
    # Use the physical sign sequence instead of the expanded permutation formula.
    data = json.loads((shell.HERE / "shell.json").read_bytes())
    for group in data["groups"]:
        for shot in group["moving"]:
            low = shot["low"]
            readings = np.array(low["probabilities"]) * low["weights"]
            values = (
                (readings[:, 0] - readings[:, 1])
                + 1j * (readings[:, 3] - readings[:, 2])
            ) / 4
            f = dict(zip(map(tuple, low["outputs"]), values[:-2], strict=True))
            word = tuple(range(4, 4 + group["uppers"]))

            def step(w, j):
                return tuple(
                    sorted((2 * j + 1 - x if x in (j, j + 1) else x) for x in w)
                )

            def sign(i, j):
                def gate(w):
                    return (1 - 1j) * f[w] / 2 + (1 + 1j) * f[step(w, i)] / 2

                def odd(w):
                    return gate(w) - gate(step(w, j))

                return (
                    f[word]
                    - f[step(word, i)]
                    + (1 + 1j) * odd(word)
                    + (1 - 1j) * odd(step(word, i))
                ) / f[word]

            r = sum(sign(i, i + 1) for i in range(2, word[-1] + 1, 2))
            l = sum(sign(j + 1, j) for j in range(3, word[-1] + 1, 2))
            assert abs(r - low["even"]) < 1e-11 and abs(l - low["odd"]) < 1e-11
            u = (r - l) / (r + l)
            gain = -np.angle(values[-2] / f[word])
            inverse = (1 / np.sqrt(1 - u**2) - np.cos(gain / 2)) / np.sin(gain / 2)
            assert abs(4 * np.arctan(inverse) - group["rest_gap"]) < 1e-10
