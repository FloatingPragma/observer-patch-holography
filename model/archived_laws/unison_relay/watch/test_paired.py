"""Read both hands on all detour deliveries. Include a collision and meter control."""

import json
from math import pi
from unittest.mock import patch
import pytest
from ..echo.test_echo import compare
from . import paired


def test_paired():
    paths, visits, readings = paired.meters()
    with patch.object(paired, "meters", return_value=(paths, visits, readings)):
        result = paired.report()
    compare(result, json.loads(paired.OUT.read_bytes()))
    assert result["settlements"] == 504
    for route, path in result["paths"].items():
        assert path["J"] == path["C"] == -8
        lo, hi = result["vacancy_minus_double"][route]
        assert lo < 40 / 9 - 2 * pi < hi < 0
        for who, expected in [("D", 8), ("V", -8)]:
            r = result["stored"][route][who]
            assert path[who]["M"] == expected
            assert r["first"]["compatible"] == [expected]
            assert len(r["first"]["forecasts"]) == 6
            assert all(a * b > 0 for a, b in r["even"]["probability"])
            for a, b in r["even"]["minus_phase_prediction"]:
                assert -0.000565 < a <= 0 <= b < 0.000565
            for q, scan in r["quadratures"].items():
                lo, hi = scan["measured"]
                assert lo < -5 * int(q) * expected / 18 < hi
    for who, count in [("D", 12), ("V", 11)]:
        scans = result["detour_minus_direct"][who]
        assert sum(len(x["unchanged_misses"]) for x in scans.values()) == count
        for scan in scans.values():
            lo, hi = scan["measured"]
            assert lo < scan["predicted"]["close"] < hi < 0
            assert lo < scan["predicted"]["midpoint"] < hi
            assert not (lo <= -5 / 18 <= hi)  # Local return alone.
            assert len(scan["thresholds"]) == 4
    # Omit the collision contact in the electric prediction. The only
    # remaining detector crossings are off the cut, losing both phases.
    for who in paired.HANDS:
        broken = {key: x.copy() for key, x in visits.items()}
        broken[0, who][-1, 21] = 0
        guess = paired.predict(readings, broken, who, (0, 1), (0, 0))
        assert all(abs(v) < 1e-10 for v in guess.values())
    # If a supplied contrast uses the wrong arm's closing meter, the
    # opening midpoint must reject it before any detector comparison.
    bad = dict(readings)
    bad[1, 0] = readings[0, 0][0], readings[1, 0][1]
    with pytest.raises(AssertionError):
        paired.predict(bad, visits, "D", (1, 0), (0, 0))
