"""Opening preparations, exact gain comparisons and replay controls."""

import json

import numpy as np
import pytest

from .. import law, run as thread_run
from . import read, run


def test_pair_and_reverse():
    result = read.measure(run.ROOT)
    assert result == json.loads((run.HERE / "result.json").read_bytes())
    a, b, ra, rb = [result["cases"][k] for k in run.KEYS]
    assert a["first_word"] == ra["first_word"] == [0, 2, 1, 1]
    assert b["first_word"] == [1, 2, 2, 1] and rb["first_word"] == [1, 2, 1, 2]
    for x, y in [(a, b), (ra, rb)]:
        assert x["losses"] == 1 and y["losses"] == 0
        assert x["nonzero"] == [53] and x["read_homes"] == [14, 32]
    assert b["read_homes"] == [32] and rb["read_homes"] == []
    assert b["nonzero"] == [53] and rb["nonzero"] == []
    assert a["price"] == b["price"] == ra["price"] == 1 / 12 and rb["price"] == 0
    assert a["field_sha256"] == b["field_sha256"]
    assert all(d["differing"] == 0 for d in result["differences"]["matched"].values())
    for name, d in result["differences"]["reversed"].items():
        changed = name in ("gain", "close", "next_lo", "next_hi")
        assert d["differing"] == int(changed)
        assert d["max_abs"] == float(changed)
    assert ra["close"] - rb["close"] == 1
    np.testing.assert_array_equal(np.subtract(ra["next"], rb["next"]), [1, 1])


def test_preparation_and_late_replay():
    rng = np.random.default_rng(run.SEED)
    rng.integers(7, size=80)
    ballots = rng.permutation(80)
    raw = np.sqrt(6.0) * rng.normal(size=(2, 120))
    first = []
    for key in run.KEYS:
        info, meters, _ = run.receive(run.ROOT, key, 79, replay=True)
        assert np.bincount(info["initial_loads"]).tolist() == [2, 76, 2]
        assert set(info["final_loads"]) == {1}
        sites, loads, mask, edge = run.design(key)
        assert sites == [14, 32, 0, 1, 2] and edge == 53
        np.testing.assert_array_equal(info["ballots"], ballots)
        np.testing.assert_array_equal(info["initial_loads"], loads)
        y = np.stack([meters["lo"][0], meters["hi"][0]])
        np.testing.assert_array_equal(np.sort(y, axis=0), np.sort(raw, axis=0))
        np.testing.assert_array_equal(y[0] > y[1], mask)
        first.append(y)
    assert np.flatnonzero((first[0] != first[2]).any(axis=0)).tolist() == [53]


def test_default_unchanged():
    # A previously published Thread settlement with no interventions.
    base = thread_run.ROOT / "L1-1481001"
    with np.load(base / "pass.npz") as tape, np.load(base / "versions.npz") as book:
        reference = (
            json.loads((base / "home.json").read_bytes()),
            dict(tape),
            dict(book),
        )
    run.check_replay(reference, law.simulate(1, 1481001))
    for invalid in ([0] * 81, [1] * 79 + [3], [1] * 79 + [0.5]):
        with pytest.raises(ValueError, match="legal opening load"):
            with run.opening(invalid):
                pytest.fail("accepted invalid preparation")


def test_scoped_opening():
    loads = run.design("A")[1]
    with pytest.raises(ValueError, match="unexpected opening seed"):
        with run.opening(loads):
            run.shuttle.np.random.default_rng(0)
    assert run.shuttle.np is np
    with run.opening(loads):
        rng = run.shuttle.np.random.default_rng(run.SEED)
        assert run.shuttle.np is np
        draw = rng.integers(7, size=80)
        np.testing.assert_array_equal(np.array([0, 1, 1, 1, 1, 1, 2])[draw], loads)
        default = np.random.default_rng(run.SEED)
        default.integers(7, size=80)
        np.testing.assert_array_equal(
            rng.integers(7, size=80), default.integers(7, size=80)
        )
    assert run.shuttle.np is np
