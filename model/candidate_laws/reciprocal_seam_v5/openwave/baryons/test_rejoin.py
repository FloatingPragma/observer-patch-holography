"""Fresh terminal controls on the same two lists."""

import json
from pathlib import Path

import numpy as np
import pytest

from . import rejoin as r


@pytest.fixture(scope="module")
def run():
    return r.report()


def test_receipt(run):
    saved = json.loads(Path(r.__file__).with_suffix(".json").read_bytes())
    for key in ("N", "P"):
        new, old = run["arms"][key], saved["arms"][key]
        assert new["stops"].keys() == old["stops"].keys()
        for stop in new["stops"]:
            np.testing.assert_allclose(
                new["stops"][stop], old["stops"][stop], rtol=0, atol=2
            )
        for item in ("parked_6", "control_7", "comparison"):
            np.testing.assert_allclose(new[item], old[item], rtol=0, atol=2)
    assert {k: v for k, v in run.items() if k != "arms"} == {
        k: v for k, v in saved.items() if k != "arms"
    }


def test_two_native_orders_and_common_calibration(run):
    v = r.profile.v5
    for arm, word, e0, e1, out in (("N", (5, 4), 0, 3, 3), ("P", (4, 5), 3, 0, 2)):
        state = v.primary(word, [(0, 1)], (e0,))
        outcomes = v.distribution(v.release(state, [(0, 1)], 1))
        assert outcomes[word[::-1], (e1,)] == pytest.approx(r.RATE, rel=0, abs=2e-14)
        assert abs(e1**2 - e0**2) == 9
        stops = run["arms"][arm]["stops"]
        np.testing.assert_allclose(
            stops["3"][out], r.RATE * sum(stops["2"][2:]), rtol=0, atol=2
        )


def test_reject_even_with_coarse_flags(run):
    a = run["arms"]["N"]["stops"]["2"][2] / r.UNIT
    b = run["arms"]["P"]["stops"]["2"][3] / r.UNIT
    for arm, error in (("N", 0.002), ("P", 0.01)):
        data = run["arms"][arm]
        reads = {k: np.array(v) / r.UNIT for k, v in data["stops"].items()}
        p, q = reads["3"][:2]
        np.testing.assert_allclose(data["parked_6"], data["stops"]["2"], atol=1, rtol=0)
        np.testing.assert_allclose(reads["3"][:2], reads["6"][:2], atol=2e-9, rtol=0)
        actual = sum(reads["6"][2:])
        assert actual - error > (p + q + error) * (max(a, b) + error)
        assert abs(sum(reads["7"][2:]) - actual) < 3e-9
        assert abs(sum(data["control_7"][2:]) / r.UNIT - actual) < 3e-9
        # Conditional probability errors follow from absolute, per-attempt rates.
        x, y = reads["6"][2:]
        u, v, z = (y, q, b) if arm == "N" else (x, p, a)
        lower = (u - 1e-4) / (v + 1e-4)
        assert lower > z + 1e-4
        assert r.mismatch(lower, z + 1e-4) > (0.251 if arm == "N" else 0.244)


def test_phase_sensitive_return(run):
    a = run["arms"]["N"]["stops"]["2"][2] / r.UNIT
    b = run["arms"]["P"]["stops"]["2"][3] / r.UNIT
    for arm, data in run["arms"].items():
        p, q, x, y = np.array(data["stops"]["6"]) / r.UNIT
        marked = data["control_7"][2] / r.UNIT
        assert abs(marked - ((1 - r.RATE) * x + r.RATE * y)) < 2e-9
        excess = data["stops"]["7"][2] / r.UNIT - marked
        assert 0 < excess <= 2 * np.sqrt(r.RATE * (1 - r.RATE) * x * y)
        bound = 2 * np.sqrt(r.RATE * (1 - r.RATE) * p * q * a * b)
        assert (excess > bound) == (arm == "P")
        if arm == "P":
            err = 0.001
            # Even maximizing over the contact mixing angle.
            assert excess - 2 * err > np.sqrt(
                (p + err) * (q + err) * (a + err) * (b + err)
            )
