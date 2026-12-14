"""Launch completeness, integer separation bounds and all-outcome reconstruction."""

from hashlib import sha256
from itertools import combinations
import json
from math import pi, sqrt

import numpy as np

from . import coherent_split as c

DATA = json.loads(c.OUT.read_bytes())
ORIGINAL = json.loads(c.previous.OUT.read_bytes())
LAYERS = ORIGINAL["layers"] * 3


def test_coherent_floor_and_controls():
    assert sha256(c.previous.OUT.read_bytes()).hexdigest() == DATA["separation_sha256"]
    assert (1 + 1e-8) ** 45 * 45 * (1e-8 + 128 / c.Q) < 6e-6
    assert sqrt(8) * 6 < 17
    for order, trial in DATA["trials"].items():
        side = "N" if order == "ULL" else "P"
        starts = trial["starts"]
        # Enumerate the launch independently of the earlier fine detector.
        panel, _ = c.previous.t.f.panel(side)
        words = ["00" + "".join(map(str, x)) for x in panel.data[0]]
        assert starts == [
            w
            for w in words
            if w.startswith("0014111") and w.endswith("1") and c.tag(w) == order
        ]
        assert len(starts) == 8
        targets, pair = c.propagate(starts, side, order, LAYERS)
        assert targets == trial["targets"]
        assert min(trial["opening_squares"]) > max(trial["closing_squares"])
        assert trial["opening_squares"] == [c.squares(w, side) for w in starts]
        assert trial["closing_squares"] == [c.squares(w, side) for w in targets]
        bound = trial["amplitude_floor_millionths"]
        assert c.positive(pair, bound + 17)
        assert not c.positive(pair, bound + 50)
        assert bound**2 > 2_500_000
        blocked = LAYERS.copy()
        blocked[8] = [8, 4]
        assert all(w[0] != "4" for w in c.reach(starts, blocked)[-1])
        assert all(w[0] != "4" for w in c.reach(starts, LAYERS[:8])[-1])
        i, j = trial["pair"]
        u, v = ((pair[0] + 1j * pair[1]) / c.Q)[:, [i, j]].T
        rates = [np.linalg.norm(u + s * v) ** 2 / 2 for s in (1, -1)]
        rates.insert(1, sum(rates) / 2)
        expected = np.array(trial["plus_marked_minus_trillionths"]) / 10**12
        assert np.max(abs(expected - rates)) < 1e-12
        assert np.min(abs(np.diff(expected))) > 4e-5
        assert max(rates) < 0.0004
        assert 17e-6 * (2 * 0.02 + 17e-6) < 7e-7


def test_all_outputs():
    unit = ORIGINAL["unit"]
    for order, trial in DATA["trials"].items():
        base = ORIGINAL["N" if order == "ULL" else "P"]
        assert c.mean_floor(trial)
        full = (
            4 * np.array(trial["electric"]) + pi / 2 * np.array(trial["odd"])
        ) / unit
        m = np.diag(full[:8].astype(complex))
        for n, (i, j) in enumerate(combinations(range(8), 2)):
            mean = (full[i] + full[j]) / 2
            m[i, j] = full[8 + 2 * n] - mean + 1j * (mean - full[9 + 2 * n])
            m[j, i] = m[i, j].conjugate()
        change = m - np.diag(trial["opening_squares"]) / 108
        assert np.linalg.eigvalsh(change)[0] > 0.495
        for i, w in enumerate(trial["starts"]):
            # Compare count 11 to the earlier sharp measurement at count 12.
            j = base["starts"].index(w)
            end = (base["electric_change"][j] + pi / 2 * base["odd"][j]) / unit
            assert abs(change[i, i] - end) < 6e-12
    assert 8 * 2 * sqrt(2) * ((4 + pi / 2) * 1e-5 + 1e-9) < 0.005
