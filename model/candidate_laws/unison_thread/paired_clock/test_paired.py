"""Release custody, complete intervals and likelihood controls."""

import json
import numpy as np
import pytest
from . import settle as s, forecast, score, blank


def stored(name):
    return json.loads((s.HERE / (name + ".json")).read_bytes())


def test_contacts_and_answers():
    for key, (level, _, arm) in s.BOOK.items():
        pairs, _, cuts, _, routes = s.layout(level)
        assert routes[0] == (0, 3, 2)
        assert len(routes) == {2: 23, 3: 159}[level]
        charge, rank, order = s.settings(level, arm)
        off, second, same = s.settings(level, "blank")
        np.testing.assert_array_equal(rank, second)
        np.testing.assert_array_equal(order, same)
        assert np.array_equal(
            np.sort(np.flatnonzero(off != charge)), np.sort(pairs[cuts.any(0)].ravel())
        )
        rows, _, sign = score.load(key)
        seen = set()
        for i, (a, m, b) in enumerate(routes):
            for j, (d, r, t, u) in enumerate(s.rounds(i)):
                w, lag = t - r, r - d
                seen.add((lag, w))
                k = 16 * i + 2 * j
                np.testing.assert_array_equal(
                    rows[k : k + 2],
                    [[0, i, a, m, d, u, lag, w], [1, i, m, b, r, t, lag, w]],
                )
                assert u - d == w + 2 * lag
        assert seen == set(s.CYCLES)
        assert len(sign) == len(set(map(tuple, rows[:, [3, 5]]))) == len(routes) * 16


@pytest.mark.parametrize("duration", [False, True])
def test_whole_cell_envelope(duration):
    rows, c, y = score.load("L2-pp")
    n = rows[:, 5] - rows[:, 4]
    end = 24 if duration else 2
    cap, _ = score.upper(c, n, y, end, 63, duration=duration)
    for x in np.linspace(0, 1, 7):
        for i in range(63):
            rate = (i + x) * end / 63
            p = np.zeros(len(y))
            for d in np.unique(n):
                use = n == d
                p[use] = (
                    abs(
                        score.parts(c[use], n[use], rate / d if duration else rate).sum(
                            1
                        )
                    )
                    ** 2
                )
            assert np.log(np.where(y == 1, p, 1 - p)).sum() <= cap[i]
    c[0, n[0] + 1] = 1e-3
    with pytest.raises(ValueError, match="degree"):
        score.upper(c, n, y, end, 63, duration=duration)


def test_scores_and_audit():
    actual = score.report()
    assert actual == stored("results")
    check = stored("audit")
    assert check["results"] == s.digest(s.HERE / "results.json")
    for key, v in actual["panels"].items():
        large = key.startswith("L3")
        assert (v["common_duration"]["log_lower"] > score.CUT) == large
        for role in ("A", "M"):
            data = v[role]
            assert any(a <= 1 <= b for a, b in data["rate"])
            assert data["phase_log"]["0.0"] > score.CUT
            assert (data["phase_log"]["0.8"] > score.CUT) == (large or role == "A")
            assert check["panels"][key][role]["min_log_outside_reported"] > score.CUT


def test_source_and_replay():
    off = stored("blank")
    assert all(off["manifest"][k] == v for k, v in blank.pin().items())
    for level, v in stored("source").items():
        assert v["changed_signs"] == v["other_active_changes"] == 0
        assert max(v["paired_errors"].values()) < forecast.PAD
        assert v["source_distance"] > 2
        arm = off["panels"][f"L{level}-blank"]
        assert max(arm["max_errors"].values()) < forecast.PAD
        assert arm["check"] < forecast.PAD
        assert arm["cost"] == 10 * 2 ** int(level) / 12
        assert abs(arm["pp"] - arm["blank"] - arm["expected"]) < 1e-7
        rows, c, y = score.load(f"L{level}-pp")
        signs = np.array([1 if i == "+" else -1 for i in arm["signs"]])
        assert np.count_nonzero(y != signs) == arm["changed"] > 0
        for i, name in enumerate(("A", "M")):
            ix = rows[:, 0] == i
            p, _ = score.point(c[ix], rows[ix, 5] - rows[ix, 4], signs[ix])
            positive = int(np.sum(signs[ix] == 1))
            assert arm["clocks"][name]["count_tail"] == score.tail(p, positive)


def test_free_and_detour():
    from . import relay, detour

    free = stored("free")
    assert free["L2-pp-blank"][3]["first_changes"] == [[244, 247, -1, 0]]
    assert not any(r["changed_gains"] for r in free["L3-pp-blank"])
    for name, experiment in (("relay", relay), ("detour", detour)):
        data = stored(name)
        assert all(data["manifest"][k] == v for k, v in experiment.pin().items())
        assert (
            list(data["records"])
            == list(data["manifest"]["cases"])
            == list(experiment.BOOK)
        )
        assert all(r["writes"] == 72 for r in data["manifest"]["cases"].values())
        assert all(
            set(v["seals"]) == {"164", "172", "244", "247"}
            for v in data["records"].values()
        )
    early = stored("relay")["records"]
    assert [k for k, v in early.items() if v["hit"]] == ["pp-011"]
    full = stored("detour")["records"]
    assert [k for k, v in full.items() if v["hit"]] == ["pp-0110", "pp-0111"]
    assert [k for k, v in full.items() if v["sign"]] == [
        "pp-0100",
        "pp-0110",
        "pp-0111",
        "pm-110010",
        "blank-110010",
    ]
    for k, v in full.items():
        assert bool(v["sign"]) == bool(s.law.trigger(np.array(v["words"])))
        assert (v["receipt"] == 52) == v["hit"]
        if k.endswith("-110010"):
            assert v["transfers"] == [
                [164, 232],
                [232, 304],
                [304, 88],
                [88, 244],
                [244, 164],
            ]
        if v["hit"]:
            assert v["words"] == [52, 68, 40]


def test_stream_indices():
    record = stored("audit_blank")
    assert record["blank_sha256"] == s.digest(s.HERE / "blank.json")
    for k, v in record["panels"].items():
        stream = v["stream"]
        assert stream["pp_minus_blank_draw_index"] == {2: 80, 3: 160}[int(k[1])]
        assert stream["unexplained_changes"] == 0
        assert v["uniform_probability_bound"] < forecast.PAD


def test_prior_equal_records_and_blind_score():
    from . import local, mixture
    from fractions import Fraction

    cases = stored("local")
    rows = cases["cases"]
    assert list(rows) == ["L2-pp", *local.BOOK]
    assert all(cases["manifest"][k] == v for k, v in local.pin().items())
    panel = stored("mixture")
    assert list(panel["words"]) == list(mixture.BOOK)
    assert all(panel["manifest"][k] == v for k, v in mixture.pin().items())
    assert {v["root"] for v in rows.values()} == {panel["root"]}
    assert len({v["root244"] for v in rows.values()}) == 9
    assert {v["probability"] for v in rows.values()} == {0, 1 / 8}
    assert {k for k, v in rows.items() if v["word"] == 40} == {
        "renew-5",
        "renew-6",
        "renew-8",
    }
    assert panel["hits"] == ["1-011", "2-011", "3-011", "4-011", "7-011"]
    assert [k for k, v in panel["words"].items() if v == [52, 68]] == panel["hits"]
    calibration = {
        k: {"root": v["root"], "probability": v["probability"]}
        for k, v in rows.items()
        if k != "L2-pp"
    }
    with pytest.raises(ValueError, match="unregistered"):
        mixture.forecast("different", calibration)
    p = Fraction(mixture.forecast(panel["root"], calibration))
    assert p == Fraction(5, 64)
    blind, shared = 0, 0
    for key, (home, peer) in panel["words"].items():
        assert (home, peer) in {(40, 40), (50, 70), (52, 68)}
        remote = Fraction(calibration["renew-" + key[0]]["probability"])
        hit = int(home == 52)
        blind += (p - hit) ** 2
        shared += (remote - hit) ** 2
    assert blind / 64 == Fraction(295, 4096)
    assert (blind - shared) / 64 == Fraction(15, 4096)
