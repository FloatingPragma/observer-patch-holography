"""A second calculation includes the actual tours before all four visits."""

from copy import deepcopy

import numpy as np
import pytest

from . import seam_cross as x
from . import seam_star_check as check
from .test_motion import same, saved

DATA = saved("seam_cross_signs")
REF = saved("seam_star_signs")
DOC = saved("seam_cross")


def test_electric_motion_and_two_control_pairs():
    same(x.make(), DOC)
    assert DOC["held_forecasts"] == 32
    assert DOC["largest_location_error"] < 2.15e-7
    assert DOC["max_error_third"] < 5.11e-8
    assert DOC["numerators"] == [[0, 0, 0], [-4, 20, -16], [-16, 0, 16], [-20, 20, 0]]
    assert all(-7.22e-6 < a < b < -6.15e-6 for a, b in DOC["effects"])
    assert all(r["probability_change_bound"] < 1.22e-8 for r in DOC["pairs"])
    lo, hi = DOC["matched_common_field_prediction"]
    a, b = DOC["effects"][2]
    assert -1.17e-5 < lo < a < b < hi < -1.87e-6
    before = deepcopy(DATA)
    del before["reserve"]
    for h in before["panels"]:
        h["records"].reverse()
    _, _, _, q, err, _ = x.analyse(before, REF)
    assert max(q[1::2, 1] - q[::2, 1]) + 2 * err[1] < -1.75e-6
    first = before["panels"][0]["records"][0]
    first["marks"].reverse()
    with pytest.raises(ValueError, match="Clock"):
        x.analyse(before, REF)
    first["marks"].reverse()
    first["current"].reverse()
    with pytest.raises(ValueError, match="Field transfer"):
        x.analyse(before, REF)


def test_four_independent_oscillator_evolutions():
    star = saved("seam_star_source")
    tours = saved("seam_ruler_signs")["tours"]
    counts = {
        tuple(r["word"]): np.array(r["counts"]) / DATA["terminal_trials"]
        for r in DATA["reserve"]
    }
    P, K = map(x.register, DATA["panels"])
    probe = 0
    site = 0
    expected = []
    for i, word in enumerate(x.KEYS):
        work = zip(np.asarray(word) @ x.beam.Q, tours, strict=True)
        end, index, _ = check.occupation(star, REF, tours=work)
        expected.append(end[4][0][2])
        site = max(site, np.max(abs(np.stack([end[3][0], end[4][0]]) - counts[word])))
        for h, series in enumerate((P, K)):
            a = DATA["panels"][h]["home"]
            contacts = [index[a, b] for b in REF["panels"][h]["ports"]]
            third = contacts if not h else [index[a, DATA["panels"][0]["home"]]]
            for bins, columns, field in [
                (series[i]["earlier"], third, end[3][1][0]),
                (series[i]["current"][0], contacts, end[3][1][1]),
                (series[i]["current"][1], contacts, end[4][1][0]),
            ]:
                measured = np.array(
                    [DATA["band"] * (2 * v / DATA["field_trials"] - 1) for v in bins]
                )
                probe = max(
                    probe,
                    max(abs(measured - np.array([s * field[c] for c, s in columns]))),
                )
    assert abs(expected[0] - expected[2]) < 1e-12
    assert abs(expected[1] - expected[3]) < 1e-12
    assert 6.6e-6 < expected[0] - expected[1] < 6.8e-6
    assert probe < 3.65e-8 < x.s.EPS and site < 4.37e-8 < x.s.BIN
