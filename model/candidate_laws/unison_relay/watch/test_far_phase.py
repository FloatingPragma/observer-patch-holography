"""Recovery from the far-return brackets and controls for the signed phase."""

import json
from unittest.mock import patch
from flint import ctx
import pytest

from ..echo.test_echo import compare
from . import far_phase as reader


def test_far_phase():
    raw = reader.runs.brackets()
    with patch.object(reader.runs, "brackets", return_value=raw):
        report = reader.report()
    compare(report, json.loads(reader.OUT.read_bytes()))
    assert report["settlements"] == 288
    for key, trial in report["meetings"].items():
        end = int(key)
        assert len(trial["predictions"]) == 8
        assert [row["signs"] for row in trial["alternatives"] if row["agrees"]] == [
            [-1, -1]
        ]
        for route, row in trial["scans"].items():
            n = end - 1 - int(route)
            assert row["compatible_absolute_moments"] == [n]
            assert row["absolute_angle"][0] < 5 * n / 18 < row["absolute_angle"][1]
            with ctx.workprec(128):
                p = {
                    (q, j): reader.bracket(raw[end, int(route), q, j])
                    for q in reader.POL
                    for j in (0, 2)
                }
                c, branches = reader.cosine(p)
                # Relabel the actual polarity settings. The angular magnitude
                # must be unchanged and the two branches must exchange.
                flip, others = reader.cosine({(q, j): p[-q, j] for q, j in p})
                assert c.overlaps(flip)
                assert branches[1].overlaps(others[-1])
                assert not branches[1].overlaps(others[1])
                # Removing the neutral contrast leaves the ratio undefined.
                p[0, 0] = p[0, 2]
                with pytest.raises(ValueError, match="neutral contrast"):
                    reader.cosine(p)
