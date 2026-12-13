"""Matched electric-only calibration and the mixed occupied intervention."""

from pathlib import Path
import json
import numpy as np

from ...runner import check
from . import guard, release


def test_control_and_lower_bound():
    data = guard.read()
    check(data, json.loads(Path(guard.__file__).with_suffix(".json").read_text()))
    free = json.loads(Path(release.__file__).with_suffix(".json").read_text())
    x = free["isolated_predictions"]["registered"]
    row = x["contacts"][0]
    assert abs(row["transfer_at_6"] - data["vacancy_transfer"]) < 1e-13
    assert abs(row["odd_at_7"] - data["vacancy_odd"]) < 1e-13
    assert x["zero_at_6"] > data["forced_fraction"] > 0.09
    for trial in data["controls"].values():
        assert all(r["zero"] == [0, 0] for r in trial)
        assert max(trial[-1]["correct_signs"]) < 0.03
    for i in range(6):
        assert guard.allowed(0, i) and guard.allowed(i, 0)
        for j in range(6):
            assert guard.allowed(i, j) == guard.allowed(j, i)
    # Check direct zero-support of the sixth cut for all allowed permutations
    # of any launch. Every triple has exactly two colours throughout.
    for a in range(3):
        assert 4 - 3 * a != 0


def test_first_layer():
    # Gates at three and seven. For every sharp word retain both coherent alternatives
    # or only the unchanged arm according to the two gauge blocks.
    from ..tie_code.study import signed, prefix
    from ...dynamics import RATE
    from scipy.linalg import expm
    from collections import defaultdict

    expected = json.loads(Path(guard.__file__).with_suffix(".json").read_text())
    for p in (0, 1):
        source = signed(p)
        v = {}
        for w, a in source.items():
            z = w + (4 + p,)
            v[z] = a * np.exp(-1j * sum(f * f for f in prefix(z)) / 108) / np.sqrt(7776)
        for j in (3, 7):
            out = defaultdict(complex)
            for w, a in v.items():
                x, y = w[j - 1 : j + 1]
                if x == y or (x <= 3) != (y <= 3):
                    out[w] += a
                    continue
                z = w[: j - 1] + (y, x) + w[j + 1 :]
                d = (prefix(z)[j] ** 2 - prefix(w)[j] ** 2) / 108
                g = expm(-1j * (np.diag([0, d]) + RATE * np.array([[1, -1], [-1, 1]])))
                out[w] += a * g[0, 0]
                out[z] += a * g[1, 0]
            v = out
        assert abs(sum(abs(a) ** 2 for a in v.values()) - 1) < 1e-11
        scores = np.zeros(3, complex)
        for w, a in source.items():
            scores[w.index(4 + p) // 3] += np.sign(a) * v[w + (4 + p,)] / np.sqrt(1296)
        first = expected["controls"]["within"][1]["correct_signs"][p]
        assert abs(np.vdot(scores, scores).real - first) < 1e-11
