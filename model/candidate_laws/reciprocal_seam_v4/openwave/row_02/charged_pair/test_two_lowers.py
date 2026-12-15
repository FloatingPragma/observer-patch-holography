"""Independently price every line of the double-transfer detector."""

from itertools import product
import json
from math import hypot, pi
from pathlib import Path

import numpy as np
import pytest

from ....runner import check
from . import two_lowers as m

DATA = json.loads(Path(m.__file__).with_suffix(".json").read_bytes())


def test_complete_reading():
    check(m.read(), DATA)
    assert DATA["electron_rest_energy"] is None
    assert DATA["calibration_keV"] == 511
    for row in DATA["settings"]:
        for bank in row["trials"]:
            low, high = bank["anchored_keV"]
            if row["routed"]:
                assert low > 13000
            else:
                assert 1021.998 < low < 1022 < high < 1022.002
        assert row["trials"][0]["banks"] == row["trials"][1]["banks"]
    assert DATA["changed"]["anchored_keV"][1] < 981


def test_charge_and_all_exterior_writes():
    links = m.m.waves.wiring(False)
    for row in DATA["settings"]:
        f = row["field"]
        base = tuple(f if i % 2 == 0 else -3-f for i in range(15))
        original = m.m.BLANK if row["routed"] else m.BLANK
        fixed = m.m.exterior(links, base, labels=original)
        assert row["strict"] == m.m.supply(links, fixed)
        assert row["writes"] == [x+3*(row["routed"] and 6 <= i <= 10) for i, x in enumerate(base)]
        # Rebuild the boundary after both transfers, at either final position.
        for trial in row["trials"]:
            for a, b in product(*[(i, i+1) for i in trial["sites"]]):
                field = row["writes"].copy()
                labels = list(m.BLANK)
                for i, j in zip(m.DONORS, (a, b), strict=True):
                    labels[i], labels[j] = 0, 5
                    for k in range(i, j):
                        field[k] += 3
                divergence = np.zeros(5120, dtype=int)
                for i, j, e in fixed["fixed"]:
                    divergence[i] += e
                    divergence[j] -= e
                for (i, j), e in zip(m.m.EDGES, field, strict=True):
                    divergence[i] += e
                    divergence[j] -= e
                for i, x in fixed["held"]:
                    divergence[i] -= m.m.CHARGE_THIRDS[x]
                for i, x in zip(m.m.PATH, labels, strict=True):
                    divergence[i] -= m.m.CHARGE_THIRDS[x]
                assert not divergence.any()


def test_four_lines_without_pulses():
    for row in DATA["settings"]:
        trials = [(p, 0) for p in row["trials"]]
        if row == DATA["settings"][0]:
            trials.append((DATA["changed"], DATA["extra"]))
        for trial, extra in trials:
            for bank, signs in zip(trial["banks"], product((1, -1), repeat=2), strict=True):
                d = np.array([s*(2*row["writes"][j]+3)/72
                              for j, s in zip(trial["sites"], signs, strict=True)])
                w = np.hypot(pi/4, d)
                angles, weights = [], []
                for branch in product((-1, 1), repeat=2):
                    angles.append(sum(pi/4+d+branch*w)+extra)
                    weights.append(np.prod((1-branch*d/w)/2))
                z = np.exp(-1j*np.array(angles))
                filt = np.mean(z[:, None]**np.arange(4), axis=1)**16
                assert max(abs(filt[1:])) < 1e-12
                assert abs(filt[0])*weights[0] > .12
                for (x, y), n in zip(bank, m.end.OFFSETS, strict=True):
                    actual = (z**n*filt) @ weights
                    assert abs(16*(x+1j*y)-8-8j-actual) < 1.2e-10
                lo, hi = m.end.bounds(m.end.line(bank, joint=True))
                assert lo < -angles[0] < hi
            expected = sum(hypot(pi/4, (2*row["writes"][j]+3)/72)-pi/4
                           for j in trial["sites"])-extra
            low, high = trial["paired"]
            assert low < expected < high


def test_incoherent_detector():
    with pytest.raises(ValueError, match="line"):
        m.end.line([[.5, .5]]*3, joint=True)
