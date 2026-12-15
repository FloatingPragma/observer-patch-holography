"""Cross-check the charge echoes and pulse cost using all 630 words and paid links."""

from copy import deepcopy
import json
from pathlib import Path

import numpy as np
import pytest
from scipy.linalg import expm

from ....dynamics import Sector, WORK_PER_PHASE
from . import recoil_work as w, test_displacement as full

DATA = json.loads(Path(w.__file__).with_suffix(".json").read_bytes())
LOW = {row["field"]: row for row in full.DATA["panels"] if row["width"] == w.m.LONG}


def test_readings_and_exclusions():
    w.verify(w.read(), DATA)
    assert DATA["electron_rest_energy"] is None
    for row in DATA["panels"]:
        parent = LOW[row["field"]]
        w.check(w.decode(parent["records"], row["record"]), row["reading"])
        assert abs(w.m.score(parent["half_exchange"])) < .001
        assert .934 < row["reading"]["max_recoil_ratio"] < .937
        assert 2.17 < row["reading"]["max_square_ratio"] < 2.18
        slope = sum(row["reading"]["crossing"])
        assert abs(slope-parent["reading"]["response"][0]["shift"][0]) < 1.6e-6
        assert .619 < sum(row["reading"]["incident"]) < .622


@pytest.mark.parametrize("row", DATA["panels"], ids=lambda p: str(p["field"]))
def test_paid_sector(row):
    f = row["field"]
    parent = LOW[f]
    link, start, x, _, sweep, back, delay = full.pulses(f, np.pi/4, True)
    left = delay(link, parent["tune"], 18, True)
    right = delay(start, parent["tune"], 18)
    sector = Sector([(j, j+1) for j in range(8)],
                    dict(enumerate([5]+[4, 0]*4)), [-3-f, f]*4)
    words = np.array(sector.words)
    moving = np.flatnonzero(words[:, 0] != 5)
    assert np.array_equal(x, np.argmax(words[moving, 1:] == 5, axis=1))

    # Obtain every complex pair of position insertions before forming the echo.
    for t, bank in enumerate(row["record"]["echoes"], 1):
        advance = np.linalg.matrix_power(sweep, t)
        bra = left@np.linalg.matrix_power(back, t)
        pairs = np.empty((8, 8), complex)
        for i in range(8):
            v = advance[:, x == i]@right[x == i]
            for j in range(8):
                pairs[j, i] = np.vdot(bra[x == j], v[x == j])
        for sites, rate in zip(w.SETS, bank, strict=True):
            mask = np.array([-1 if i in sites else 1 for i in range(8)])
            assert abs(mask@pairs@mask-w.m.score(rate)) < 1e-9

    # Pick a column of the filtered cross term. Its charged factor is isolated.
    v = np.zeros(630, complex)
    v[moving] = right[:, np.argmax(np.linalg.norm(right, axis=0))]
    v /= np.linalg.norm(v)
    a = sector._generator((1, 3, 5, 7))
    before = expm(-1j*a)@v
    np.testing.assert_allclose(abs(before)**2 @ (words == 5), abs(v)**2 @ (words == 5),
                               atol=1e-9, rtol=0)
    for k, cut in enumerate((2, 4, 6)):
        swap = np.searchsorted(moving, sector.swaps[cut, moving])
        live = np.isin(x, (cut-1, cut))
        miss = right.copy()
        miss[live] = (right[live]+right[swap[live]])/2
        assert abs(np.vdot(left, miss)-w.m.score(row["record"]["misses"][k])) < 1e-9

        def work(angle):
            pulse = np.exp(1j*angle*(np.argmax(words == 5, axis=1) > cut))
            return sector.work(before*pulse, (2, 4, 6))["total"]/WORK_PER_PHASE

        for angle in (.4, 1.3):
            even = ((work(angle)+work(-angle))/2-work(0))/(1-np.cos(angle))
            assert abs(even-row["reading"]["predicted"][k]) < 1e-6


def test_reject_incomplete_or_incompatible_tests():
    base = DATA["panels"][0]
    parent = LOW[base["field"]]["records"]
    broken = deepcopy(base["record"])
    broken["misses"][1] = parent["stops"][0]["blank"]
    with pytest.raises(ValueError, match="price mismatch"):
        w.decode(parent, broken)
    broken = deepcopy(base["record"])
    broken["echoes"][0].pop()
    with pytest.raises(ValueError, match="Missing position"):
        w.decode(parent, broken)
    with pytest.raises(ValueError, match="Unresolved ruler"):
        w.positive(np.array([[1., 1.], [1., 1.00001]]))


def test_reject_edited_probabilities_even_after_recomputing_summaries():
    altered = deepcopy(DATA)
    row = altered["panels"][0]
    row["record"]["misses"][1][0] += 1e-8
    row["reading"] = w.decode(LOW[row["field"]]["records"], row["record"])
    with pytest.raises((AssertionError, ValueError)):
        w.verify(DATA, altered)


def test_replay_across_a_rounding_boundary():
    replay = deepcopy(DATA)
    row = replay["panels"][0]
    row["record"]["echoes"][0][1][1] += 5e-10
    row["reading"] = w.decode(LOW[row["field"]]["records"], row["record"])
    original = DATA["panels"][0]["reading"]["predicted"][0]
    assert row["reading"]["predicted"][0] != original
    w.verify(replay, DATA)

    # Matching the stored summary is wrong if the replay rounded differently.
    row["reading"]["predicted"][0] = original
    with pytest.raises(ValueError, match="Reading changed"):
        w.verify(replay, DATA)
