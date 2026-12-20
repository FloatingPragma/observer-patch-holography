from math import acos
import json
from pathlib import Path
import pytest
from scipy.integrate import quad
from ..echo.test_echo import compare
from . import optical as op
from .interior_clock import report


def test_sign_and_aliasing():
    rows = report()
    compare(
        rows, json.loads(Path(__file__).with_name("interior_clock.json").read_bytes())
    )
    for row in rows:
        chi = acos(row["cosine"])
        q, eta = row["q"], row["eta"]
        times = []
        for lo, hi in ((-16, 0), (0, 16)):
            times.append(quad(lambda t: 1 / op.values(t, chi, q, eta), lo, hi)[0])
        assert [row["before"], row["after"]] == pytest.approx(times)
        assert row["span"] < 35
        if eta:
            assert row["difference"] * eta > 0 and row["max_timestamp_error"] > 0.00052
            assert (
                op.size(-16, q, eta)["volume"] - op.size(16, q, eta)["volume"]
            ) * eta > 0
        else:
            assert row["difference"] == 0
        assert row["integer_durations"] == ([14, 14] if q else [16, 16])
