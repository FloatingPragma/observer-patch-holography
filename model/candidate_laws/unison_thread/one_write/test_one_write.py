"""Small checks on the complete releases, independent of the raw archive mount."""

import itertools
import json
import math
import numpy as np
import pytest

from . import settle as s, travel, ordinary, remote


def load(stem):
    return json.loads((s.HERE / (stem + ".json")).read_bytes())


def test_archives_and_controls():
    ref = load("read")
    audit = load("audit")
    assert ref["manifest"] == audit["manifest"] == s.digest(s.HERE / "manifest.json")
    for level, arms in ref["cases"].items():
        length = 5 * (2 ** (1 + int(level)) - 1)
        for tag, q in arms.items():
            r = audit["cases"][f"L{level}-{tag}"]
            assert (
                r["transfers"]
                == q["steps"]
                == {"00": 0, "01": 0, "10": length // 2, "11": length}[tag]
            )
            assert len(set(q["ring"])) == len(q["ring"]) == length
            assert (q["origin_words"][1] == 52) == (tag == "11")
            assert (q["far_words"][0] == 52) == (tag[0] == "1")
            if tag == "11":
                assert r["A_hand_origin"] == r["A"]
                assert r["B_hand_origin"] != r["A"]
                assert r["scale"]["retained"] == pytest.approx(
                    load("scale")[level]["product_range"]
                )
        assert arms["10"]["signs"][0] == arms["11"]["signs"][0]


def test_subsequence_matches_enumeration():
    q = load("read")["cases"]["1"]["11"]
    faces = s.sphere.sphere(1)
    tri = faces[q["ring"][:8] + [q["start"]]]
    d = travel.chords(s.geometry.chart(faces).xyz[tri])
    assert np.min(d) >= 0 and d[0, -1] == 0
    for k in (0, 1, 20):
        matrix = travel.cost(d, 5, k)
        costs = []
        for n in range(len(d) - 1):
            for via in itertools.combinations(range(1, len(d) - 1), n):
                stops = [0, *via, len(d) - 1]
                costs.append(sum(matrix[a, b] for a, b in zip(stops, stops[1:])))
        assert travel.path(matrix)[0] == pytest.approx(max(costs))


def test_shortcuts_and_calibration():
    for level, data in load("travel").items():
        w = data["W"]
        r = load("scale")[level]
        assert 0 < w < r["radius_floor"] and r["runs"] == 1
        # Even the largest allowed product leaves more than one write.
        wmin = math.sqrt(20 * 4 ** int(level) * math.sqrt(3) / (16 * math.pi))
        assert 2 * wmin * data["far_chord"] > 1
        assert data["all_flat"] >= data["unit_lapse_flat_round"] > 1
        assert data["static_k_all"] > data["static_k_far"] > 0
        k = data["static_k_all"]
        assert sum(math.acosh(1 + (k * w * c) ** 2 / 2) / k for c in data["legs"]) > 1
        alt = data["example"]
        assert alt["loop_time_cap"] < 1
        assert math.hypot(1, alt["k"] * alt["W"]) == pytest.approx(alt["central_lapse"])


def test_ordinary_independent_and_followup():
    picked = load("selection")
    audited = load("natural_audit")
    assert audited["selection"] == s.digest(s.HERE / "selection.json")
    assert audited["choice"] == picked["choice"] == "L2-1632005"
    assert sum(row["appointments"] for row in audited["cases"].values()) == 557280
    assert sum(row["returns"] for row in audited["cases"].values()) == 2725
    for name, row in load("outcomes")["ordinary"].items():
        assert row["B"] == audited["cases"][name]["B"]
        assert (row["flat_round"] > row["span"]) == (name != remote.KEY)
        for alt in load("full")[name].values():
            assert (alt["flat_round"] > alt["span"]) == (name != remote.KEY)
    assert load("remote")["selection"] == audited["selection"]
    v = load("remote-results")
    for q in v["alternate"]["bounds"].values():
        assert q["chain"] > 3 and q["vertex"] > 3
    assert len(v["results"]) == 8
    for arms in v["results"].values():
        plain, rev = arms["original"], arms["far"]
        assert rev["receives_B"] and not rev["forwards_B"]
        assert not any(arms[t]["receives_A"] for t in ("launch", "both", "far"))
        assert all(rev["earlier_A_unchanged"].values())
        assert rev["first_A_change"] == plain["edges"][-1][0]
        assert plain["edges"][-1][-1] in (52, 28)
        assert rev["edges"][-1][-2:] == [40, 40]
        assert plain["edges"][-1][3:5] == rev["edges"][-1][3:5]


def test_altered_witnesses():
    trip = load("selection")["cases"]["L2-1632005"]["selected"]
    t = trip["start"]
    shape = (t + trip["span"], 320, 3)
    w, peers, slot = (np.zeros(shape, dtype=int) for _ in range(3))
    for label, i, k, j, h, x, y in trip["contacts"]:
        for a, u, b, v, code in ((i, k, j, h, x), (j, h, i, k, y)):
            peers[label - 1, a, u] = b
            slot[label - 1, a, u] = v
            w[label - 1, a, u] = code

    def traced():
        return ordinary.first(t, trip["anchor"], trip["value"], (w, peers, slot))

    assert traced() == (trip["moves"], trip["contacts"])
    w[t, 216, 0] = 0  # like encounter
    assert traced() is None
    w[t, 216, 0] = 40  # two singles instead of the requested vacancy
    with pytest.raises(ValueError, match="lost path"):
        traced()
