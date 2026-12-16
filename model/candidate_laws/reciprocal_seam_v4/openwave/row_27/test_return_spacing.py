"""Check the tagged returns and a one-count delay under the same fixed mirror."""

from fractions import Fraction as F
import json

import numpy as np

from . import return_spacing as rs
from . import triangle_echo as tr
from ...runner import check


def test_continuing_run():
    data = rs.report()
    check(data, json.loads(rs.OUT.read_bytes()))
    assert data["sends"] == [0, 4096] and data["gain"] == 1 / 4
    assert data["stops"] == [1, 2, 3, 4, 5, *range(4096, 4102)]
    for row in data["cases"]:
        assert abs(row["row_bound"] - 7 / 3) < 1e-12
        assert abs(row["second_before_launch"]) < 1e-14
        assert abs(row["previous_at_second_send"]) > 0.09
        if not row["cancel_second"]:
            # Isolate the raw response to the second drive separately for every
            # first sign and mirror setting. The background at 4096 is not reset.
            raw = np.array(row["raw_127"])
            for a in (-1, 1):
                for on in (0, 1):
                    plus = rs.ARMS.index((a, 1, on))
                    minus = rs.ARMS.index((a, -1, on))
                    np.testing.assert_allclose(
                        raw[6:, plus] - raw[6:, minus],
                        2 * a * raw[:5, plus],
                        atol=2e-12,
                        rtol=0,
                    )


def test_exact_first_legs_and_resolution():
    chart, _, _, src = rs.sphere_input.build(False)
    data = json.loads(rs.OUT.read_bytes())
    assert src == data["source"]
    for station, sites in [(346, [127, 128]), (84, [40, 41])]:
        for site in sites:
            assert any(station in chart.seams[k] for k in chart.curl[site])
    err = 20 * 1e-7
    threshold = 0.00005
    for row in data["cases"]:
        mirror = row["mirror"]
        single = tr.impulse(chart, 1, tr.SENDS["single"], mirror)
        leg = 1 if mirror == 41 else 2
        assert single[: leg - 1] == [0] * (leg - 1)
        reverse = single[leg - 1]
        assert reverse == (F(1, 3) if leg == 1 else F(2, 27))
        for shot in ["first", "second"]:
            cancel = shot == "second" and row["cancel_second"]
            drive = tr.SENDS["cancel" if cancel else "single"]
            outward = tr.impulse(chart, 1, drive, mirror)
            j = leg + int(cancel)
            assert outward[: j - 1] == [0] * (j - 1)
            coeff = reverse * outward[j - 1] / 4
            if cancel:
                assert coeff == F(-1, 3402)
            taps = row[shot]
            assert max(map(abs, taps[: j + leg - 1])) + err < threshold
            assert abs(taps[j + leg - 1] - float(coeff)) < 2e-12
            assert threshold + err < abs(coeff)
