"""Record, timetable, independent propagation and scoring checks."""

import json
import numpy as np
import pytest

from ...unison_loom import reader
from .. import clock_trial
from ..wall_balance import power
from . import check, closing, depth, replication, timing


def saved(name):
    return json.loads((timing.HERE / (name + ".json")).read_bytes())


def test_recreate_all_four_sign_scores():
    report = saved("timing")
    assert report["pins"] == [power.FRESH, power.LOOM]
    for key, info, tape, *_ in power.receipts("fresh"):
        streams = []
        for arm, pin in zip(timing.ARMS, report["pins"], strict=True):
            base = power.HERE / "fresh" / arm
            streams.append(
                clock_trial.read(base, key, power.manifest(base, pin)[key])[2]
            )
        # No loop or closing report is disclosed to either sign forecast.
        keep = {k: tape[k] for k in ("lo", "hi")}
        signs = np.stack(streams, axis=-1)
        row = timing.analyze(info, keep, signs, report["speed"])
        proposed = closing.analyze(info, keep, signs, report["speed"])
        for actual, reference in [
            (row, report["cases"][key]),
            (proposed, saved("closing")["panels"]["fresh"]["cases"][key]),
        ]:
            for tag in ("all", "charged"):
                assert actual[tag]["n"] == reference[tag]["n"]
                for field in ("advantage", "log_affinity"):
                    for k, v in reference[tag][field].items():
                        np.testing.assert_allclose(
                            actual[tag][field][k], v, atol=2e-5, rtol=1e-7
                        )
    assert report["pool"]["all"]["n"] == 7487
    assert report["pool"]["charged"]["n"] == 2721


def test_proper_time_and_reference_orientation():
    key, info, tape, *_ = next(power.receipts("fresh"))
    grid = reader.layout(info)
    speed = saved("timing")["speed"]
    # Compare complete sign distributions under both frame conventions.
    diff = tape["lo"][: timing.WIDTH] - tape["hi"][: timing.WIDTH]
    with pytest.raises(ValueError, match="speed bound"):
        timing.paths(info, diff, grid, grid.visits, speed, (0.1,))
    versions = []
    for mode in [False, True]:
        actual, _ = timing.paths(
            info, diff, grid, grid.visits, speed, (1.0,), closing_frame=mode
        )
        replay = check.independent(
            info, tape, grid.visits, speed, (1.0,), closing_frame=mode
        )
        np.testing.assert_allclose(actual, replay, atol=1e-6, rtol=0)
        versions.append(actual)
    raw, aligned = versions
    # The timing change alone matters for Spindle. In the closing frame
    # only a proper time loss affects the probability.
    np.testing.assert_allclose(aligned[:, 0], aligned[:, 2], atol=1e-12, rtol=0)
    assert np.max(abs(aligned[:, 1, 0] - aligned[:, 0, 0])) > 1e-4
    assert np.max(abs(raw[:, 2, 0] - raw[:, 0, 0])) > 0.01


def test_scoring_and_joint_affinity():
    p = np.array([[0.1, 0.2], [0.7, 0.6]])
    q = 1 - p
    bits = np.array([[1, 0], [0, 1]], bool)
    s = timing.stats(dict(public=p, trip=q, trip_fixed=p), bits, ["trip"])
    np.testing.assert_allclose(
        s["advantage"]["trip"], np.log([0.1 * 0.3 / 0.9 / 0.7, 0.8 * 0.6 / 0.2 / 0.4])
    )
    np.testing.assert_allclose(
        np.exp(s["log_affinity"]["trip"]), (2 * np.sqrt(p * q)).prod(0)
    )


def test_replication_counts_and_custody():
    def compare(table, expected):
        joined = timing.pool(table)
        for tag in ("all", "charged"):
            assert joined[tag]["n"] == expected[tag]["n"]
            for field in ("advantage", "log_affinity"):
                for k, v in expected[tag][field].items():
                    np.testing.assert_allclose(
                        joined[tag][field][k], v, rtol=1e-9, atol=1e-9
                    )

    r = saved("replication")
    c = saved("closing")
    assert r["pins"] == replication.PINS
    assert r["calibration"] == c["calibration"] == timing.CALIBRATION
    assert len(replication.tasks(timing.HERE)) == 96
    for name, expected in zip(replication.PINS, [33233, 32208], strict=True):
        panel = r["panels"][name]
        assert c["pins"][name] == r["pins"][name]
        assert len(panel["cases"]) == 48
        assert panel["pool"]["wait"]["charged"]["n"] == expected
        for key, row in panel["cases"].items():
            assert ("half" in row) == (row["checks"]["minimum_fraction"] < 0.5)
            assert 0 < row["checks"]["peak_speed"] < 1
            assert row["checks"]["error"] < 1e-6
            assert row["wait"]["charged"]["n"] == row["fast"]["charged"]["n"]
            assert (
                c["panels"][name]["cases"][key]["all"]["n"] == row["wait"]["all"]["n"]
            )
    for doc in [r, c]:
        rows = {k: v for p in doc["panels"].values() for k, v in p["cases"].items()}
        if doc is r:
            for measure in ("wait", "half", "fast"):
                part = {k: v[measure] for k, v in rows.items() if measure in v}
                compare(part, doc["pool"][measure])
        else:
            assert len(rows) == 100
            compare(rows, doc["pool"])


def test_depth_bound_and_paths():
    r = saved("depth")
    rows = {k: v for p in r["panels"].values() for k, v in p["cases"].items()}
    assert len(rows) == 100
    result = depth.summarize(rows)
    for tag, total in result.items():
        assert total["tv_billionths"] == r["pool"][tag]["tv_billionths"]
        assert total["signs"] == sum(v[tag]["signs"] for v in rows.values())
        for row in rows.values():
            h = row[tag]["histogram"]
            assert sum(h) == row[tag]["signs"]
            assert sum(k * n for k, n in enumerate(h)) == row[tag]["moves"]
            assert sum(k * k * n for k, n in enumerate(h)) == row[tag]["squares"]
    assert result["active"]["signs"] == 247071
    assert result["prefix"]["signs"] == saved("closing")["pool"]["all"]["n"]
    for stages in result["active"]["layers"]:
        d = 0.186

        def tau(x):
            return np.sqrt(stages**-2 - (x / 5.37) ** 2)

        assert (tau(2 * np.sin(d / 2)) - tau(d)) ** 2 < float(depth.difference2(stages))
    with pytest.raises(ValueError):
        depth.difference2(32)
    key, info, tape, *_ = next(power.receipts("fresh"))
    signs = []
    for name, pin in zip(timing.ARMS, r["pins"]["fresh"], strict=True):
        folder = power.HERE / "fresh" / name
        signs.append(clock_trial.read(folder, key, power.manifest(folder, pin)[key])[2])
    pair = np.stack(signs, axis=-1)
    edges = depth.geometry(info)
    assert depth.counts(info, pair, edges) == rows[key]
    # Independent time-by-time route lookup on the first 48 active writes.
    from .. import clock

    mesh = reader.layout(info)
    mask = pair[: clock.STOP, :, 0] != 0
    dsg = clock.design(info, (tape["lo"] - tape["hi"])[: clock.STOP], mask.astype(int))
    _, tags = clock_trial.routes(info, mesh, dsg, mask)
    assert (
        np.bincount(tags[dsg["write"] <= 48, 2]).tolist()
        == rows[key]["prefix"]["histogram"]
    )
    pair[0, 0, 0] = 1 if pair[0, 0, 0] == 0 else 0
    with pytest.raises(AssertionError):
        depth.counts(info, pair, edges)
