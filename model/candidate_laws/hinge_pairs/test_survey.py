"""Audit the measured survey and its limits using both executions and exact algebra."""

from itertools import combinations
import json
from pathlib import Path
import numpy as np
import pytest
import sympy as sp

from . import survey_reader as reader, survey_trial as trial

ROOT = Path(__file__).parent


def panels(control):
    folder = ROOT.parent / "hinge_corners" if control else ROOT
    return json.loads((folder / "survey.json").read_text())


def measured_counts(row):
    x = np.zeros((12, 20), dtype=int)
    for i, cols in enumerate(row["sharp"]):
        x[i, cols] = 1
    return x


@pytest.mark.parametrize("control", [False, True])
def test_survey(control):
    rows = trial.survey(control)
    if rows != panels(control):
        pytest.fail("Changed sharp tables, code or withheld predictions")
    for row in rows:
        assert row["individual"] == [12] * 20
        assert row["joint"] == 12 and row["solo"] == 1320
        assert row["held"] == 95040 and row["changed"] > 0
        assert row["inside_misses"] and row["swap_misses"]
        assert len(row["same_centre"]) == 15 and min(row["same_centre"]) > 0
        assert row["chart"]["all_contrasts"] == 11
        assert row["code"]["radius"] == 2 and row["code"]["distance"] == 5


def test_independent_projector_and_anchors():
    # Build the projector directly by polynomial interpolation on the raw
    # spectrum, without constructing adjacency or an opposite assignment.
    for row in panels(False):
        data = measured_counts(row)
        chart, a, b = reader.chart(data)
        k = sp.Matrix((data @ data.T).tolist())
        ident = sp.eye(12)
        top = 5 + 2 * sp.sqrt(5)
        low = 5 - 2 * sp.sqrt(5)
        assert k.eigenvals() == {15: 1, top: 3, 3: 5, low: 3}
        proj = ident
        norm = sp.Integer(1)
        for other in (15, 3, low):
            proj = proj * (k - other * ident)
            norm *= top - other
        g = sp.diag(sp.radsimp(4 / sp.expand(norm)) * proj, 0).applyfunc(sp.expand)
        c = sp.sqrt(5) / 5
        assert g[:12, :12] == sp.Matrix(a.tolist()) + c * sp.Matrix(b.tolist())
        i, j, h = chart["anchors"]
        select = sp.eye(13)[[12, j, h], :] - sp.ones(3, 1) * sp.eye(13)[i, :]
        m = select * g * select.T
        assert m == sp.Matrix(
            [[1, 1 + c, 1 + c], [1 + c, 2 + 2 * c, 1 + c], [1 + c, 1 + c, 2 + 2 * c]]
        )
        assert all(m[:i, :i].det() > 0 for i in (1, 2, 3))
        cof = m.adjugate().applyfunc(sp.expand)
        assert (g * select.T * cof * select * g - m.det() * g).applyfunc(
            sp.expand
        ) == sp.zeros(13)


def test_all_error_supports_and_limits():
    data = measured_counts(panels(False)[0])
    words = reader.signatures(data)
    for i, j in combinations(range(20), 2):
        bad = words.copy()
        bad[:, i] += 7
        bad[:, j] -= 5
        assert np.array_equal(reader.correct(words, bad, 2), words)
    bad = words[:1].copy()
    bad[0, np.flatnonzero(data[0])[:3]] = 1
    assert np.array_equal(reader.correct(words, bad, 2)[0], data[0])
    with pytest.raises(ValueError, match="unique"):
        reader.correct(words, np.full_like(bad, 7), 2)
    with pytest.raises(ValueError, match="Ambiguous"):
        reader.guarantee(words[[0, 0]])


def test_held_channel_or_wrong_calibration():
    data = measured_counts(panels(True)[0])
    sharp = np.column_stack([data, np.zeros(12, dtype=int)])
    trial_row = sharp[[0]] + sharp[[1]]
    assert np.array_equal(
        reader.decode(sharp, trial_row),
        np.eye(12, dtype=int)[[0]] + np.eye(12, dtype=int)[[1]],
    )
    trial_row[0, -1] = 1
    with pytest.raises(ValueError, match="fit"):
        reader.decode(sharp, trial_row)
    data[1] = data[0]
    with pytest.raises(ValueError, match="rank"):
        reader.decode(data, data)
    with pytest.raises(ValueError):
        reader.chart(data)
