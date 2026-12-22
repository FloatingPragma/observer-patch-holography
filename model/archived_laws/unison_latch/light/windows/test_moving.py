"""Direct ray crossings, proper clocks and delivery checks on L1."""

import json

import numpy as np
import pytest

from . import moving


def arrival(path, launch, degrees):
    """Independent interception with the receiver's piecewise linear trajectory."""
    t, r = path
    i = 2 * launch
    theta = np.radians(degrees)
    ray = np.array([np.cos(theta), np.sin(theta)])
    origin = np.array([r[i], 0])

    def delay(x):
        return x - t[i] - np.linalg.norm(np.interp(x, t, r) * ray - origin)

    lo, hi = t[i], t[-1]
    if delay(hi) < 0:
        return -1, None
    for _ in range(60):
        mid = (lo + hi) / 2
        if delay(mid) < 0:
            lo = mid
        else:
            hi = mid
    clock = np.arange(len(t)) / 2
    when = np.interp(hi, t, clock)
    target = np.interp(hi, t, r) * ray
    return when, (target - origin) / (hi - t[i])


@pytest.mark.parametrize("model", ["loop", "gain"])
def test_proper_time_and_direct_light(model):
    events = moving.path(model)
    dt, dr = np.diff(events)
    assert min(dt) > 0 and (abs(dr) < dt).all()
    np.testing.assert_allclose(dt**2 - dr**2, 0.25, rtol=0, atol=1e-10)
    angles = [
        31.717474,
        36,
        58.282526,
        60,
        63.434949,
        72,
        90,
        108,
        116.565051,
        120,
        121.717474,
        144,
        148.282526,
    ]
    for w in (0, 2, 3):
        start = w - int(w > 0 and model == "gain")
        observed = []
        for angle in angles:
            when, velocity = arrival(events, start, angle)
            assert when > w
            assert np.linalg.norm(velocity) == pytest.approx(1, abs=1e-10)
            observed.append(int(np.ceil(when)) - w)
        assert observed == [1, 1, 2, 2, 2, 2, 3, 3, 4, 4, 4, 4, 5]
    # A fourth gain separates both retrospective fits from the timing by incidence.
    start = 4 if model == "loop" else 3
    when, _ = arrival(events, start, 60)
    assert np.ceil(when) == (7 if model == "loop" else 5)


def test_station_shell_is_transparent():
    # A hard wall would invalidate this particular direct path.
    events = moving.path("loop")
    when, direction = arrival(events, 0, 144)
    assert 3 < when < 4
    t, r = events
    xyz = np.array([r[0], 0]) + (t[6] - t[0]) * direction
    assert np.linalg.norm(xyz) > r[6] + 0.3


def test_records():
    data = moving.report()
    stored = json.loads(moving.OUT.read_bytes())
    assert data["receipts"] == stored["receipts"]
    for model, result in data["results"].items():
        assert result["scores"] == stored["results"][model]["scores"]
        for row in result["structure"]:
            assert row["vertex_hits"] == row["vertex_total"] == 5040
            assert row["offsite_hits"] == row["offsite_total"] == 14280
        for k, expected in enumerate(((9231, 9263), (9263, 9263), (7428, 9243))):
            totals = result["scores"].values()
            counts = tuple(
                sum(s[k].get(key, 0) for s in totals) for key in ("matched", "isolated")
            )
            assert counts == expected
        assert len(result["examples"]) == 6
        for example in result["examples"]:
            assert example["isolated"][0]
            assert example["predicted"] == example["first"][0]
