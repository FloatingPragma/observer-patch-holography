"""Cross-check clock transfer, errors and finite wave moments."""

from itertools import product
import json
from pathlib import Path
from flint import fmpq as Q
import numpy as np
import pytest
from . import centroid, cone, relay, relay_trial

RESULTS = json.loads(Path(__file__).with_name("relays.json").read_text())


@pytest.mark.parametrize("record", RESULTS, ids=lambda r: str(r["level"]))
def test_observers(record):
    if relay_trial.experiment(record["level"]) != record:
        pytest.fail("Changed timing, pulse or held forecast")
    for group in record["arms"]:
        paths = group["paths"]
        interior = [i for path in paths for i in path[:-1]]
        assert len(set(interior)) == len(interior)
        assert all(path[-1] == record["centre"] for path in paths)
        for path, (rate, shift, later) in zip(paths, group["calibration"], strict=True):
            assert (Q(rate), Q(shift)) == (1, len(path) - 1)
            assert later >= 4
        for r in group["results"]:
            assert r["local"] == [
                [t] if i < 2 else [] for i, t in enumerate(r["assigned"])
            ]
        for lo, hi in group["shifts"]:
            assert hi < 0 or lo > 0
        if record["level"] == 4:
            assert group["shifts"][0][0] * group["shifts"][1][0] < 0


def test_transfer():
    got = cone.experiment()
    if got != json.loads(Path(__file__).with_name("cone.json").read_text()):
        pytest.fail("Changed cross-level comparison")
    observed = sum(1 + 3 * r * (r + 1) // 2 for r in range(10))
    for run in got["comparisons"]:
        assert run["held"] == 9 * (observed - 1)
        assert run["next_disagreements"] > 0
    assert got["quiet_errors"] > 0 and got["pulse_words"] > got["quiet_errors"]
    assert got["rotation_errors"].count(0) == 1


def test_unresolved_books():
    t = np.array([1, 2, 3], dtype=object) * Q(1)
    assert relay.identify({5: t}, [t + 1, t]) == {5: 1}
    with pytest.raises(ValueError, match="Ambiguous"):
        relay.identify({5: t}, [t + relay.EPS, t])
    with pytest.raises(ValueError, match="Duplicate"):
        relay.identify({5: t, 7: t}, [t])
    with pytest.raises(ValueError, match="Clock witnesses"):
        relay.agreed({1: 2}, {1: 3})
    assert relay.tolerance(14) < relay.LIMIT < Q(12, 10**9)


def test_centroid_errors():
    # Directly project a sequence of two short, one-lane reports and exhaust
    # sign choices of their measurement errors.
    y = np.array([[[1], [2], [3]], [[4], [-1], [3]]], dtype=object) * Q(1)
    e = Q(1, 8)
    for high in (False, True):
        lo, hi = centroid.centroid(y, [e], high)
        for signs in product((-1, 1), repeat=y.size):
            z = y + np.array(signs).reshape(y.shape) * e
            mean = z.sum(axis=1, keepdims=True) / 3
            component = z - mean if high else z * 0 + mean
            mass = (component**2).sum(axis=(1, 2))
            assert lo <= mass[1] / sum(mass) <= hi
    with pytest.raises(ValueError, match="Unresolved"):
        centroid.centroid(y * 0, [e], False)
