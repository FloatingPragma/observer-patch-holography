"""Read the receipts, check custody and try to break the clock inference."""

import json
import numpy as np
import pytest

from . import (
    audit,
    grid,
    mixed,
    modes,
    phase,
    prepare,
    probe,
    rate,
    read,
    remote,
    repeat,
    sweep,
)

HERE = prepare.HERE


def saved(name):
    return json.loads((HERE / (name + ".json")).read_bytes())


def test_both_sides_of_each_crossing():
    decoded = read.report()
    checked = saved("audit")
    assert checked["writes"] == 1247
    assert checked["pure_pairs"] == 72
    assert sum(v["writes"] for v in saved("records/manifest")["cases"].values()) == 1247
    for name, v in decoded["groups"].items():
        np.testing.assert_allclose(
            v["mean"], checked["held_mean"][name], atol=1e-8, rtol=0
        )
    assert abs(decoded["groups"]["mp"]["dipole_z"][1]) < 5
    for seed, rows in checked["free"].items():
        for k, row in rows.items():
            pair = decoded["cases"][seed]["pairs"][k]
            assert pair["first_visit"] == row["visit"]
            assert pair["boundary_visit"] == row["crossed_either"]
            assert pair["common_reads"] == row["opposite_sign"]
    assert decoded["cases"]["1581101"]["pairs"]["pm-mm"]["boundary_visit"] == 13


def test_alternative_reconstruction():
    independently = audit.report()
    assert independently["free"] == saved("audit")["free"]
    assert independently["max_loop_error"] < read.PAD
    assert independently["max_closing_error"] < read.PAD


def test_shift_and_missing_modes():
    a, b = (phase.view(arm) for arm in ("pp", "pm"))
    p = phase.compare(a, b)
    a.answers[:] = 0
    b.answers[:] = 0
    assert phase.compare(a, b) == p
    assert p["phase"] == pytest.approx(-10 / 3)
    assert p["error"] < 1e-10
    assert [row["plus"] for row in repeat.score()["arms"].values()] == [1, 31]
    panel = modes.report()
    assert 0.031 < panel["share"] < 0.032
    assert panel["comparison"]["lowest_three"]["observed_gain"] > 70
    assert abs(panel["comparison"]["remaining"]["observed_gain"]) < 0.1
    b.codes[6, 11, 1] = 40
    with pytest.raises(AssertionError):
        phase.compare(a, b)


def test_held_calibration_and_coverage():
    rebuilt = remote.report()
    fixed = saved("remote")
    for arm in remote.ARMS:
        for a, b in zip(
            remote.model(rebuilt["groups"][arm]),
            remote.model(fixed["groups"][arm]),
            strict=True,
        ):
            np.testing.assert_allclose(a, b, atol=1e-9, rtol=0)
    assert rebuilt["difference"] < 1e-9
    outer = rate.report()["models"]
    assert len(outer["native"]["pp"]["possible"]) == 3
    assert len(outer["native"]["pm"]["possible"]) == 1
    assert outer["unknown"]["pm"]["possible"][0][0] < 0.82
    assert rate.contrast([[0, 1], [2, 3]], [[0, 1], [8, 9]]) == [[-3, 1], [5, 9]]


def test_active_matches_are_legal_but_reused_archives_fail(tmp_path):
    doc = saved("probe")
    assert len(set(r["active"] for r in doc["cases"].values())) == 1011
    assert sum(probe.counts(HERE / "probe.json")["pp"]) == 103
    a, b = list(doc["cases"].values())[:2]
    b["file"] = a["file"]
    path = tmp_path / "bad.json"
    path.write_text(json.dumps(doc))
    with pytest.raises(ValueError, match="repeated"):
        probe.counts(path)


@pytest.mark.parametrize("free", [False, True])
def test_clock_enclosure(free):
    book, counts = sweep.data(HERE / "trials.json")
    fit = rate.Clock(book["groups"]["pm"], counts["pm"], free, grid.N)
    rng = np.random.default_rng(101)
    r = rng.uniform(0.01, 1.99, 90)
    g = rng.uniform(-np.pi, np.pi, 90)
    dr, dg = 0.006, 0.01
    lower, upper = fit.bounds(r, g, dr, dg)
    for x in (-1, 0, 1):
        for y in (-1, 0, 1):
            z = remote.amplitude(fit.c, fit.z, r + dr * x, g + dg * y if free else None)
            value = fit.base - fit.ll(abs(z) ** 2).sum(0)
            assert np.all(lower <= value)
            if y == 0:
                assert np.all(value <= upper)


def test_grid_signs_and_phase():
    rebuilt = grid.forecast()
    orig = saved("grid")
    for arm in remote.ARMS:
        np.testing.assert_allclose(
            [r["p"] for r in rebuilt["groups"][arm]],
            [r["p"] for r in orig["groups"][arm]],
            atol=1e-10,
            rtol=0,
        )
    out = sweep.report()
    model = out["models"]["unknown"]
    f = out["mixed"]
    for arm, n in zip(remote.ARMS, (147, 140), strict=True):
        assert sum(r["plus"] for r in out["counts"][arm]) == n
        [(lo, hi)] = model[arm]["possible"]
        assert 0.8 < lo < 1 < hi
        distance = {
            r: max(abs(np.array(f["measured"][arm]) - v) / f["half_width"])
            for r, v in f["expected"].items()
        }
        assert distance["0"] > 1 and max(distance["1"], distance["0.8"]) < 1
    path = mixed.setup_path(*mixed.inputs(grid.SEED))
    for r in (0, 0.8, 1):
        forecast = mixed.mixed(*mixed.pair(mixed.rates(path, r), (2, 2), (20, 1)))
        assert forecast == pytest.approx(complex(*f["expected"][str(r)]), abs=1e-10)
    with pytest.raises(ValueError):
        mixed.weights([0] * 5, np.arange(5))
    _, tape = grid.base("pp")
    with pytest.raises(AssertionError):
        grid.verify_meter(tape, tape, 0, 0)
