"""Check the matched random input audit, including two unlike early responses."""

import pytest

from . import coupling


@pytest.fixture(scope="module")
def data(latch_archive_replay):
    return coupling.report()


def test_all_controls_replayed_and_all_swaps_scored(data):
    for name, late in (("stream", (59, 62)), ("addressed", (0, 0))):
        result = data[name]
        assert result["replayed"] == 9  # six controls and three swaps
        a, b = result["stats"].values()
        assert (a["shared"], b["shared"]) == (544, 333)
        assert (a["flipped"], b["flipped"]) == late
        assert (a["mask_changes"], b["mask_changes"]) == (35, 27)
        assert a["U"] == 72
    a, b = data["stream"]["stats"].values()
    assert (a["C"], b["B"]) == (14, 67)
    assert (a["early"] + b["early"], a["isolated"] + b["isolated"]) == (132, 1433)
    a, b = data["addressed"]["stats"].values()
    assert (a["C"], b["B"]) == (17, 75)
    assert (a["early"] + b["early"], a["isolated"] + b["isolated"]) == (58, 1532)


def test_unmoved_threshold_two_shifted_ranks(data):
    ref = data["base49"]
    assert ref["probability"] == pytest.approx(0.3017206995325273, abs=1e-11)
    assert ref["rank"] == 16 and ref["next_order"] == [51, 46, 69]
    for edge, v in ((55, 23), (71, 2)):
        x, y = (data[k]["cases"][edge] for k in ("stream", "addressed"))
        assert x["vertex"] == y["vertex"] == v
        assert x["rank"] == y["rank"] == 17
        assert x["probability"] == ref["probability"] == y["probability"]
        assert x["draw"] < ref["probability"] < y["draw"] == ref["draw"]
        assert x["sign"] == 1 and ref["sign"] == y["sign"] == -1
        assert x["priority85"] < 0 < y["priority85"] == ref["priority85"]
        assert x["next_order"] == [46, 69, 51]
        assert x["gain12"] == 0 and y["gain12"] == ref["gain12"] == -1
        assert x["local"]["gain_edges"] == [12] and x["local"]["max_delta"] > 0.22
        assert not y["local"]["gain_edges"] and y["local"]["max_delta"] == 0
        assert x["first"] == [4] * 3 and y["first"] == [6] * 3


def test_914_carries_a_load_through_ordered_appointments(data):
    x, y = (data[k]["cases"][39] for k in ("stream", "addressed"))
    assert x["path"] == y["path"]
    for trial in (x, y):
        assert trial["vertex"] == 28 and trial["first"] == [5] * 3
        assert trial["local"]["gain_edges"] == [105]
        assert trial["local"]["max_delta"] > 0.22
    assert all(p["loads"] == [1, 1, 1, 1] for p in data["base_path"][-4:])
    path = y["path"]
    assert [p["e"] for p in path] == [39, 35, 36, 78, 80, 40, 44, 105]
    for prev, nxt in zip(path, path[1:]):
        (shared,) = set(prev["homes"]) & set(nxt["homes"])
        a, b = prev["homes"].index(shared), nxt["homes"].index(shared)
        assert prev["loads"][2 + a] == nxt["loads"][b] == 2
        assert (prev["w"], prev["slots"][a]) < (nxt["w"], nxt["slots"][b])
    assert path[-1]["loads"] == [2, 1, 1, 2]
