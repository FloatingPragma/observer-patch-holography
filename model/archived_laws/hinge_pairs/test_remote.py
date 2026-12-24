"""Independent checks for the remote pulsed measurements."""

import json
from fractions import Fraction as Q
from pathlib import Path
import numpy as np
import pytest
from . import remote, rings


@pytest.mark.parametrize(
    "seed,control",
    [(14130257, False), (14130258, False), (14130259, False), (14130257, True)],
)
def test_receivers(seed, control):
    root = Path(__file__).parent
    if control:
        root = root.parent / "hinge_corners"
    data = json.loads((root / f"remote_{seed}.json").read_text())
    assert remote.survey(seed, control) == data
    for i, group in enumerate(data["groups"]):
        assert len({h for region in group["receivers"] for h in region}) == 36
        loaded = i == int(seed == 14130258)
        d = 7 if loaded and not control else 5
        for j, y in enumerate(group["channels"]):
            if seed == 14130259 or j and not loaded:
                assert y is None
                continue
            a, b = 1 - Q(6 * (1 + j), d * d), Q(2, d * d)
            assert [Q(y["a"]), Q(y["b"])] == [a, b]
            assert list(map(Q, y["cosines"])) == [a + 3 * b, a - 3 * b]
            assert y["cosines"][1 - j] == group["clock"][1 - j]
            assert list(map(Q, y["ratios"][2])) == [1, 14 * a]
            # Closed forms independent of the recursive walk calculation.
            assert list(map(Q, y["ratios"][1])) == [
                1,
                10 * a,
                60 * a * a - 6 + 48 * b * b,
                280 * a**3 - 70 * a + 672 * a * b * b,
            ]
            if j:
                # A pure copy of the simultaneously measured ordinary sum fails.
                assert y["ratios"][0][1] != group["channels"][0]["ratios"][0][1]
                # Replace a block of the decoded reports by those of the other channel.
                for errors in (5, 8):
                    pair_reports = []
                    a_reports = []
                    for index in range(18):
                        radius = index // 6 + 1
                        channel = group["channels"][int(index >= errors)]
                        values = list(map(Q, channel["ratios"][radius - 1]))
                        if radius < 3:
                            pair_reports.append(rings.infer(values[:3], radius))
                            a_reports.append(pair_reports[-1][0])
                        else:
                            a_reports.append(values[1] / 14)
                    if errors == 5:
                        assert rings.vote(pair_reports) == (a, b)
                    assert rings.vote(a_reports) == a


def test_region_exclusion():
    s = remote.Screen(5)
    links = remote.contacts(s, False)
    all_sets = []
    for i in (0, 1, 3, 4):
        h = remote.CENTRES[i]
        sites, _, peer = remote.detector(s, links, h, remote.TURNS[i])
        seen = {h}
        for depth in range(1, 13):
            seen.update(s.across[list(seen)].ravel())
            assert set(sites) & seen == set(sites[: 6 * (depth // 4)])
            if depth == 2:
                assert seen.isdisjoint(peer[0].ravel())
        for j in range(18):
            group = {sites[j], *peer[0][j].ravel()}
            assert len(group) == 4 and all(k.isdisjoint(group) for k in all_sets)
            all_sets.append(group)


def test_wrong_station_reports_and_held_pulse():
    for k in (3, 6, 9):
        for errors in (range(k), range(k, 2 * k)):
            reports = [(5, 2)] * (2 * k)
            for i in errors:
                reports[i] = (6, 3)
                if i % k == k - 1:
                    with pytest.raises(ValueError, match="No majority"):
                        rings.vote(reports)
                else:
                    assert rings.vote(reports) == (5, 2)
    a, b = Q(37, 49), Q(2, 49)
    values = []
    for r in range(1, 4):
        series = rings.predict(a, b, r)
        book = np.array([0] * (2 * r - 2) + list(series), dtype=object)
        values.append([(1, (book * 49**7).reshape(6, 1)) for _ in range(6)])
    assert rings.read(values)["cosines"] == ["43/49", "31/49"]
    values[2][4][1][-1, 0] += 1
    with pytest.raises(ValueError, match="Different pulse"):
        rings.read(values)
    values[0] = [(1, np.zeros((6, 1), dtype=object))] * 6
    with pytest.raises(ValueError, match="Silent ring"):
        rings.read(values)


def test_finite_ratio_margin():
    error = Q(1, 100000)
    for d in (5, 7):
        b = Q(2, d * d)
        for coeff, lin, den in ((24, 6, 40), (60, 10, 48)):
            da = error / lin
            d2 = (error + coeff * 2 * da) / den
            db = b / 500
            assert d2 < 2 * b * db - db * db
            assert da + 3 * db < Q(1, 1000)
    # c_s >= 0.999 and c_g <= 43/49+0.001
    assert Q(998, 1002) * Q(999, 1000) * (1 + (1 - Q(43, 49) - Q(1, 1000)) / 3) > Q(
        103, 100
    )
