"""Independent integral and null-distance comparisons."""

import json
from itertools import product

import numpy as np
import pytest
from scipy.integrate import quad

from . import rail_ball as b
from .test_motion import same, saved


def test_receipt():
    same(json.loads(json.dumps(b.make())), saved("rail_ball"))


def test_motion_from_conformal_durations():
    for panel in saved("rail_history")["panels"].values():
        e = np.asarray(panel["events"])
        s, X = e[:, :, 0], e[:, :, 1:]
        for k, mode in product([0, 2 * np.pi], ["comoving", "proper"]):
            edge, reach = b.speeds(s, X, k, mode)
            for t, x, v, w in zip(s, X, edge, reach, strict=True):
                y = x / np.exp(k * t[:, None]) if mode == "proper" else x
                for i in range(3):
                    dist = quad(lambda u, k=k: np.exp(-k * u), t[i], t[i + 1])[0] * v[i]
                    assert abs(np.linalg.norm(y[i + 1] - y[i]) - dist) < 1e-11
                if k:
                    for a, Y, z in zip(t, y, w, strict=True):
                        horizon = quad(lambda u, k=k: np.exp(-k * u), a, np.inf)[0] * z
                        assert abs(horizon - np.linalg.norm(Y)) < 1e-10
            bounds = b.enclosure(
                s, X, panel["time_radius"], panel["space_radius"], k, mode
            )
            for sign in product([-1, 1], repeat=4):
                z = np.array(sign)
                st = s + z * panel["time_radius"]
                vec = X + z[:, None] * panel["space_radius"] * np.array([0.0, 0.0, 1.0])
                for key, val in zip(
                    ("travel", "eventual_report"),
                    b.speeds(st, vec, k, mode),
                    strict=True,
                ):
                    lo, _, hi = bounds[key]
                    assert lo - 1e-10 <= val.max() <= hi + 1e-10


def test_radar_round_trips_and_horizon():
    x = np.array([[0, 3, 4]])
    t = np.array([2.0])
    for k in [0, 0.5]:
        a, z = b.echo(t, x, k, "proper", 3)
        for u, v in ((a, t), (t, z)):
            assert quad(lambda q, k=k: 3 * np.exp(-k * q), u.item(), v.item())[
                0
            ] == pytest.approx(5 * np.exp(-2 * k))
        st, r = b.invert(a, z, k, 3)
        assert st.item() == pytest.approx(2.0)
        assert r.item() == pytest.approx(5.0)
    with pytest.raises(ValueError, match="horizon"):
        b.echo(t, x, 1, "proper", 5)
