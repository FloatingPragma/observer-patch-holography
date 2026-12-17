"""Checks for the local-calibration certificate."""

import json
from fractions import Fraction as F
from math import log

from . import sharp


def test_replay():
    out = sharp.evaluate()
    saved = json.loads((sharp.HERE / "sharp.json").read_text())
    assert json.loads(json.dumps(out)) == saved
    assert (out["raw"], out["public"], out["archive"]) == (1536, 1150, 340)
    assert out["controls"] == {
        "closed_gate": 12,
        "other_fields": 224,
        "other_fields_with_nonunique_single": 114,
    }
    assert out["d_counts"] == {"2": 41, "3": 43, "4": 14}
    assert out["independent_rate_checks"] == {"7": 55, "9": 44, "10": 70}


def test_witness_from_public_records():
    # Verify the distinguishing event without collars, dynamics or a fitted score.
    reg = json.loads((sharp.COMMON / "stationarity/ceiling.json").read_text())
    cells = json.loads((sharp.COMMON / "consensus/public.json").read_text())
    index = 32 + reg["sites"].index(785)
    results = []
    for sign in (1, -1):
        prob = F(0)
        for x, y, c in sharp.WITNESS:
            i = x if c * sign > 0 else y
            f, n = reg["words"][i]
            if f[11]:
                prob += F(abs(c), 18) * sum(
                    F(w, n) for r, w, *_ in cells[i].values() if r[index] == "1"
                )
        results.append(prob)
    assert results == [F(1, 3), F(5, 18)]


def test_affine_in_inverse_d():
    # The mixture certificate gives the matching lower bound using the dual norm.
    eps = log(256 / 243) / 6
    for d, sign in ((2, -1), (3, 1), (4, -1)):
        slope = log(8 / 9) - eps + 4 * log(3 / 2) / d
        assert abs(slope - log(d / (d - 1)) - sign * eps) < 1e-14
    assert abs((6 * log(4 / 3) - 9 * log(3 / 2) + 3 * log(2)) / 18 - eps) < 1e-14
