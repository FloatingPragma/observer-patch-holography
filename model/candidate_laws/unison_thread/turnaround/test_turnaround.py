"""Replay and rescore the controlled settlements, with no access to future signs."""

import json
from math import log
from shutil import copyfile, copytree

import numpy as np
import pytest

from ...unison_loom.connection import Mesh
from . import check, forecast, observe, prepare, score


# V,H,A,M,B in the assigned order, which is different from sorting by A.
PATHS = [
    [0, 3, 1, 18, 19],
    [5, 7, 6, 9, 11],
    [12, 15, 13, 33, 35],
    [22, 61, 41, 43, 40],
    [24, 27, 26, 65, 45],
    [29, 31, 30, 64, 46],
    [36, 39, 38, 72, 54],
    [48, 51, 50, 53, 73],
]
STATIONS = {0, 79} | {p[i] for p in PATHS for i in (2, 4)}
SEEDS = range(1541001, 1541129)


def _json(name):
    return json.loads((prepare.HERE / name).read_bytes())


def test_manifest_and_replay():
    assert prepare.STARTS == SEEDS
    keys = [prepare.key(s) for s in SEEDS]
    report = _json("results.json")
    receipts = _json("receipts.json")
    assert list(report["cases"]) == list(receipts["copies"]) == keys
    assert (
        report["manifest"]
        == receipts["manifest"]
        == prepare.digest(prepare.ROOT / "manifest.json")
    )
    assert report["plan"] == prepare.pin()["plan"]
    assert report["followup"] == prepare.digest(prepare.HERE / "JOINT_PLAN.md")
    for name, seed in zip(keys, SEEDS, strict=True):
        dest = prepare.ROOT / name
        journal = json.loads((dest / "home.json").read_bytes())
        assert journal["law"] == "unison_thread" and journal["schedules_checked"] == 2
        with np.load(dest / "pass.npz") as tape, np.load(dest / "versions.npz") as book:
            # A full second-order run from preparation, including every private read.
            prepare.check_replay((journal, tape, book), prepare.execute(seed))


def test_reject_broken_custody(tmp_path):
    seed = SEEDS[0]
    copyfile(prepare.ROOT / "manifest.json", tmp_path / "manifest.json")
    name = prepare.key(seed)
    case = copytree(prepare.ROOT / name, tmp_path / name)
    prepare.read(seed, tmp_path)
    with (case / "versions.npz").open("ab") as out:
        out.write(b"x")
    with pytest.raises(ValueError, match="changed records"):
        prepare.read(seed, tmp_path)


def _draws(seed, info, tape):
    # The rearrangement controls winners. Verify every absolute opening
    # contrast against the unchanged ordinary stream, including later writes.
    rng = np.random.default_rng(seed)
    rng.integers(7, size=80)
    assert rng.permutation(80).tolist() == info["ballots"]
    for t, (lo, hi) in enumerate(zip(tape["lo"], tape["hi"], strict=True)):
        a, b = np.sqrt(6) * rng.normal(size=(2, len(lo)))
        np.testing.assert_allclose(abs(lo - hi), abs(a - b), atol=2e-13, rtol=0)
        rng.normal(size=tape["rate"][t].shape)
        rng.normal(size=len(lo))


def _timing(seed, info, rows):
    assert info["strict_repairs"] == len(rows) == 8
    assert info["final_loads"] == [1] * 80 and info["stop_flags"][-1] == 0
    assert list(prepare.paths(info["neighbors"])) == PATHS
    assert sum(n != 1 for n in info["initial_loads"]) == 16
    by_origin = {r["origin"]: r for r in rows}
    rng = np.random.default_rng([seed, 441])
    assigned = {}
    markers = set()
    for k, (v, h, a, m, b) in enumerate(PATHS):
        assert (info["initial_loads"][v], info["initial_loads"][a]) == (0, 2)
        wait = 1 if (seed - SEEDS[0] + k) % 2 == 0 else 3
        assigned[a] = wait
        i, j, z, w = np.minimum(rng.geometric(0.5, size=4), 3)
        r = by_origin[a]
        d, u, s, t = [r[key] for key in ("departure", "arrival", "send", "back")]
        assert (d - 2, u - d, s - u - wait, t - s) == (i, j, z, w)
        assert r["net"] == r["elapsed"] - r["remote"] == j + w
        assert r["overhead"] == r["t"] - t and r["overhead"] in (1, 2)
        assert r["cancel"][2:] == [a, h] and r["j"] == a and r["b"] == b
        assert not r["ambiguous"] and r["dwell"] == list(range(u + 1, s))
        places = r["closes"]
        assert len(places) == r["t"] + 1
        assert places == [a] * d + [m] * j + [b] * (s - u) + [m] * w + [a] * (
            r["overhead"] + 1
        )
        for mark in r["launch"] + r["reply"]:
            assert tuple(mark) not in markers
            markers.add(tuple(mark))
    return assigned


def _off_path(info, tape, rows, predictions):
    # Negative control of the reader. No altered history is scored as data.
    touched = {i for r in rows for event in r["events"] for i in event[2:4]}
    edges = [e for e, pair in enumerate(Mesh(info).ends) if touched.isdisjoint(pair)]
    assert edges
    header, meters = score.inputs(info, tape, max(r["t"] for r in rows))
    # Exclude write 1, which initializes the links. Keep order and mean fixed.
    delta = (meters["lo"][1:, edges] - meters["hi"][1:, edges]) / 2
    assert np.all(delta != 0)
    meters["lo"][1:, edges] += delta
    meters["hi"][1:, edges] -= delta
    changed = check.predictions(header, meters, rows)
    expected = [[r["p"], r["skip"]] for r in predictions]
    np.testing.assert_allclose(changed, expected, rtol=0, atol=1e-10)


def _compare(prediction, saved):
    for key, value in prediction.items():
        if isinstance(value, (float, dict)):
            assert saved[key] == pytest.approx(value, abs=1e-10)
        else:
            assert saved[key] == value


def test_stations_timing_and_scores():
    seals = _json("receipts.json")["copies"]
    report = _json("results.json")
    groups = {"1": [], "3": []}
    for seed in SEEDS:
        name = prepare.key(seed)
        copies = prepare.read(seed, extra=sorted(STATIONS - {0, 79}))
        by_site = {view[-1]["receiver"]: view for view in copies}
        assert set(by_site) == STATIONS
        assert [by_site[i][-1] for i in sorted(by_site)] == seals[name]
        info, tape = by_site[0][:2]
        _draws(seed, info, tape)
        rows = observe.routes(info, tape["lab"])
        assigned = _timing(seed, info, rows)
        predictions = score.checked(by_site[0], by_site[79], rows)
        _off_path(info, tape, rows, predictions)
        for row, pred, saved in zip(
            rows, predictions, report["cases"][name], strict=True
        ):
            _compare(pred, saved)
            assert all(row[k] == v for k, v in saved["labels"].items())
            t, a = row["t"], row["j"]
            assert (
                by_site[a][2][t - 1, a]
                == saved["sign"]
                == by_site[row["b"]][2][t - 1, a]
            )
            groups[str(assigned[a])].append(saved)
    for key, group in groups.items():
        assert len(group) == 512
        _summary(report["by_assigned"][key], group)


def _summary(summary, rows):
    p = np.array([r["p"] for r in rows])
    y = np.array([r["sign"] for r in rows])
    assert np.isin(y, [-1, 1]).all()
    assert summary["n"] == len(y) and summary["plus"] == sum(y > 0)
    assert summary["expected"] == pytest.approx(p.sum(), abs=1e-9)
    assert summary["max_error"] < 1e-7
    chance = np.where(y > 0, p, 1 - p)
    for key in ("launch", "reply", "skip"):
        q = np.array([r[key] for r in rows])
        null = np.where(y > 0, q, 1 - q)
        value = np.log(chance - 1e-7).sum() - np.log(null + 1e-7).sum()
        assert summary["logs"][key] == pytest.approx(value, abs=1e-9)
    d = p - [r["launch"] + r["reply"] - r["both"] for r in rows]
    d2 = np.array([r["d2"] for r in rows])
    factors = (abs(1 + y * d) - 1e-7) ** 2 / (1 + d2 + 1e-7)
    assert summary["logs"]["joint"] == pytest.approx(np.log(factors).sum(), abs=1e-9)
    # Independent inclusive Poisson-binomial tails at zero perturbation.
    pmf = np.array([1.0])
    for x in p:
        pmf = np.convolve(pmf, [1 - x, x])
    n = summary["plus"]
    tail = min(1, 2 * pmf[: n + 1].sum(), 2 * pmf[n:].sum())
    assert summary["count"]["low"] - 1e-12 <= tail <= summary["count"]["high"] + 1e-12


def test_totals():
    report = _json("results.json")
    rows = [r for trial in report["cases"].values() for r in trial]
    assert len(rows) == 1024
    _summary(report["full"], rows)
    for k, batch in enumerate((rows[:512], rows[512:]), 1):
        _summary(report["halves"][str(k)], batch)
    for k in range(1, 6):
        _summary(
            report["by_full_writes"][str(k)], [r for r in rows if len(r["dwell"]) == k]
        )
    for key, total in report["full"]["logs"].items():
        assert report["above"][key] == (total > log(100 if key == "joint" else 300))
    timing = report["timing"]
    assert timing["supplied"] == [256, 256, 320, 128, 64]
    net = np.bincount([r["labels"]["net"] for r in rows])
    assert timing["net_2_to_6"] == net[2:].tolist()
    overhead = np.bincount([r["labels"]["overhead"] for r in rows])
    assert timing["release_overhead"] == overhead.tolist()


def test_release_prefix_and_rejected_markers():
    info, tape = prepare.read(SEEDS[0])[0][:2]
    rows = observe.routes(info, tape["lab"])
    r = min(rows, key=lambda item: item["t"])
    assert r["t"] < info["passes"]
    head, prefix = score.inputs(info, tape, r["t"])
    assert "seed" not in head and head["passes"] == r["t"]
    assert set(prefix) == {"lo", "hi", "lab"}
    assert all(len(column) == r["t"] for column in prefix.values())
    expected = forecast.predictions(info, tape, [r])[0]
    assert forecast.predictions(head, prefix, [r])[0] == pytest.approx(
        expected, abs=1e-12
    )
    assert check.predictions(head, prefix, [r])[0] == pytest.approx(
        (expected["p"], expected["skip"]), abs=1e-10
    )
    for marker in ("launch", "reply"):
        with pytest.raises(ValueError, match="markers"):
            check.predictions(head, prefix, [dict(r, **{marker: r[marker][:-1]})])
    with pytest.raises(ValueError, match="outside observation window"):
        check.predictions(*score.inputs(info, tape, r["t"] - 1), [r])


@pytest.mark.parametrize("key", ["phase", "confirm"])
def test_ordinary_separate(key):
    saved = _json("ordinary.json")[key]
    actual = score.ordinary(key)
    assert (
        saved["source"] == actual["source"]
        and len(saved["rows"]) == len(actual["rows"]) == 1
    )
    _compare(actual["rows"][0], saved["rows"][0])
