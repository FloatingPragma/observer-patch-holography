"""Calibrate controlled permutations on every input and check the four spectral scans."""

import json
from pathlib import Path

import numpy as np
import pytest
from scipy.linalg import expm, schur

from ....runner import check
from . import charge_order as m

DATA = json.loads(Path(m.__file__).with_suffix(".json").read_bytes())
TURNS = json.loads(Path(m.turns.__file__).with_suffix(".json").read_bytes())


def test_calibrated_replies():
    check(m.read(), DATA)
    assert DATA["electron_rest_energy"] is None
    for panel in DATA["panels"]:
        record = panel["record"]
        assert panel["tag"] == [8, 10, 12]
        np.testing.assert_allclose(np.sum(record["parked"], axis=0), 1, atol=1e-10, rtol=0)
        np.testing.assert_allclose(np.sum(record["live"], axis=0), [9/14, 19/28, 5/7],
                                   atol=2e-7, rtol=0)
        with pytest.raises(ValueError, match="Uncalibrated"):
            m.decode({**record, "transfer": [0]*9})


@pytest.mark.parametrize("panel", DATA["panels"], ids=lambda p: str(p["field"]))
def test_seven_generators_on_both_branches(panel):
    s = m.turns.booking([panel["field"], -3-panel["field"]]*5)
    lookup = {w: i for i, w in enumerate(s.words)}
    pos = np.argmax(np.array(s.words) == 5, axis=1)
    for i in range(9):
        j = i+1 if i < 8 else i-1
        read, control, hop = m.detector(s, i)
        first = np.flatnonzero(pos == i)[0]
        link = min(i, j)
        pair = [first, s.swaps[link, first]]
        h = s._generator([link])[np.ix_(pair, pair)]
        assert abs(abs(expm(-1j*h)[0, 1])**2-hop) < 1e-12
        assert abs(hop-panel["record"]["transfer"][i]) < 1e-10
        # Both sets of 70 columns, including relative phases.
        selected = np.flatnonzero((pos == i) | (pos == j))
        eye = np.eye(630, dtype=complex)
        for k in set(range(9))-{i, j}:
            targets = []
            for loc in selected:
                word = list(s.words[loc])
                if pos[loc] == j:
                    word[i], word[k] = word[k], word[i]
                targets.append(lookup[tuple(word)])
            np.testing.assert_allclose(control(eye[:, selected], k), eye[:, targets],
                                       atol=1e-12, rtol=0)
        with pytest.raises(ValueError):
            read(eye, i, j)


@pytest.mark.parametrize("panel", DATA["panels"], ids=lambda p: str(p["field"]))
def test_windows_in_full_words(panel):
    s = m.turns.booking([panel["field"], -3-panel["field"]]*5)
    sweep = np.eye(630)
    for group in TURNS["joined"]:
        sweep = expm(-1j*s._generator(group)) @ sweep
    tri, vectors = schur(sweep, output="complex")
    w = tri.diagonal()
    i, j = np.where(np.triu(abs(w[:, None]-w) < DATA["chord_width"], 1))
    pos = np.argmax(np.array(s.words) == 5, axis=1)
    p = np.array([(abs(vectors[pos == k])**2).sum(axis=0) for k in range(9)])
    contrasts = abs(p[:, i]-p[:, j]).max(axis=0)
    record = panel["windows"]
    assert len(i) == record["pairs"]
    assert abs(min(contrasts)-record["least_site_contrast"]) < 1e-7
    assert min(contrasts) > .0097
    for match in record["paired"]:
        ends = []
        for profile in match["sites"]:
            errors = abs(p.T-profile).max(axis=1)
            assert min(errors) < 1e-8
            ends.append(w[errors.argmin()])
        assert abs(abs(ends[1]-ends[0])-match["chord"]) < 1e-9
