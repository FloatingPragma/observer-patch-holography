"""Compare lower bounds, measured returns and a wrong clock origin."""

import math

import pytest

from . import ruler as r


def test_ten_matched_origins_and_possible_exits():
    dates = r.admit(r.PATH)
    links, _, _ = r.registration()
    m, radial, pairs = r.certificate(dates, links)
    assert m == 4 and r.PATH[m] == 1557804352
    assert dates[m] == [4038, 4039, 4039, 4037, 7108, 7107, 7109]
    for col in zip(*dates, strict=True):
        assert [t - min(col) for t in col] == radial == [abs(j - m) for j in range(10)]
    assert len(pairs) == 29
    assert [0, 5] in pairs and [1, 6] in pairs
    assert dates[0] == dates[8] and [0, 8] not in pairs
    # Withdraw the extra link. All radial certificates survive, four others drop out.
    plain = {k: v for k, v in links.items() if k != (1, 6)}
    assert r.certificate(dates, plain) == (
        m,
        radial,
        [[i, j] for i, j in pairs if i >= m or j <= m],
    )
    with pytest.raises(ValueError, match="faster"):
        r.certificate(dates, links | {(4, 9): 99})


def test_charged_front_on_same_calendar():
    # Independent leading path calculation. Each crossed cut goes from 0 to ±4 or back.
    g = math.pi / 4
    w = math.hypot(g, 8 / 108)
    p = (g * math.sin(w) / w) ** 2
    links, _, _ = r.registration()
    trial = r.launch(list(range(10)), links, 4)
    assert trial["contacts"] == {5: 3, 3: 4}
    assert trial["period"] == 4
    for hit in trial["results"]:
        j = r.PATH.index(hit["mirror"])
        d = abs(j - 4)
        first = 4 if j < 4 else 3
        assert hit["joint_first"] == hit["response_first"] == first + 4 * d
        assert hit["mark"] == [7, 6, 5, 4, None, 3, 6, 9, 10, 11][j]
        expected = p ** (2 * d) * (1 - p) ** ((j < 4) + (j not in (0, 9)))
        assert abs(hit["joint_probability"] - expected) < 1e-13
        assert hit["joint_probability"] > 0.000958
        assert abs(hit["contrast_at_joint"]) > 0.0238
        # Measuring every elapsed interval from the *first* of both mouths fails on the left.
        assert hit["visits"] == d + 0.25 * (j < 4)


def test_route_choice_and_echo_calibration():
    data = r.report()
    assert data["one_link_calibrations"] == {3: 1, 5: 1}
    assert data["other_routes"] == [
        [[4, 5, 6, 1, 0], 4],
        [[4, 3, 2, 1, 6, 7, 8, 9], 7],
        [[1, 6], 1],
        [[1, 2, 3, 4, 5, 6], 5],
    ]
    assert len(data["readings"]) == 9
    assert data["readings"][3][6] < 0 < data["readings"][4][6]
