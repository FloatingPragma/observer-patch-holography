"""Direct six-word replay, angle wrapping, and Planck-tick conversions."""

from itertools import permutations
import json
from math import pi
from pathlib import Path

import numpy as np
import pytest
from scipy.linalg import expm

from . import beat_floor as b

SAVED = json.loads(Path(b.__file__).with_suffix(".json").read_bytes())


def test_two_line_exclusions():
    b.check(b.read(), SAVED)
    assert SAVED["absolute_rest_energy"] is None
    for key, n, counts, bound in (
        ("six_lines", 6, 2, 1.241e26),
        ("twenty_five_lines", 25, 6, 6.65e24),
    ):
        for r in SAVED[key].values():
            assert r["lines"] == n and r["counts"] == counts
            # Independent h times cycles per second, with the nominal tick.
            energy = (
                6.62607015e-34
                * (r["lower_radians"] / (2 * pi))
                / (counts * 5.391247e-44)
                / 1.602176634e-19
            )
            assert energy > bound
            assert abs(energy / r["nominal_lower_eV"] - 1) < 1e-14
    assert (
        abs(b.floor([0.1, 2 * pi - 0.3, 2.0], 0.01, 2)["lower_radians"] - 0.38) < 1e-12
    )
    with pytest.raises(ValueError, match="Unresolved"):
        b.floor([0.1, 2 * pi + 0.10001], 0.001, 2)


def test_two_contacts_and_slowest_signal():
    # H,A,B in order. Upper, lower, vacancy. Visit AB first on this copy.
    words = list(permutations("ULV"))
    field = [
        ((-3 + 3 * (w[0] == "L")) ** 2 + (3 * (w[2] == "L")) ** 2) / 108 for w in words
    ]
    u = marked = np.eye(6)
    for j in (1, 0):
        pairs = []
        for w in words:
            flip = list(w)
            flip[j], flip[j + 1] = flip[j + 1], flip[j]
            pairs.append(words.index(tuple(flip)))
        h = np.diag(field) + (np.eye(6) - np.eye(6)[pairs]) * pi / 4
        step = expm(-1j * h)
        u = step @ u
        marked = abs(step) ** 2 @ marked
    values = np.linalg.eigvals(u)
    angles = np.sort(np.angle(values))
    gaps = np.diff(np.r_[angles, angles[0] + 2 * pi])
    t = SAVED["targeted"]
    assert abs(t["target"] - min(gaps)) < 1e-13
    assert sum(abs(gaps - t["target"]) < 1e-13) == 2
    v = p = np.eye(6)[words.index(tuple("ULV"))]
    score = np.array([(w[2] == "V") - (w[2] == "U") for w in words])
    y = []
    for _ in range(6977):
        y.append((score @ abs(v) ** 2, score @ p))
        v = u @ v
        p = marked @ p
    for row in t["readings"]:
        a = row["first_sweep"]
        window = np.array(y[a : a + 1024])
        # Equivalent periodic Hann weights. Overall time origin drops from magnitude.
        j = np.arange(1024)

        def line(w):
            return (
                abs((1 - np.cos(2 * pi * j / 1024)) * np.exp(-1j * w * j) @ window)
                / 512
            )

        x, mark = line(t["target"])
        alt = line(t["target"] + 0.02)[0]
        np.testing.assert_allclose(
            [x, mark, alt],
            [row[k] for k in ("amplitude", "marked", "detuned")],
            atol=1e-11,
            rtol=0,
        )
        assert 0.0945 < x < 0.0946 and mark < 6e-8 and alt < 0.0007
        assert alt + 6 * 0.007 < 0.05 < x - 6 * 0.007
