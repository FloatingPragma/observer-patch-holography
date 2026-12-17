"""Verify the two counters against direct gates, measured ranges and shell phases."""

import json

import numpy as np

from . import rail_modes as m
from .test_motion import same, saved
from .test_rail_motion import alternate


def test_receipt():
    same(json.loads(json.dumps(m.make())), saved("rail_modes"))


def test_no_training_on_held_sites():
    U = alternate()
    d = saved("rail_modes")
    truth = sum(
        weight
        * np.array(
            [abs(np.linalg.matrix_power(U, n + wait)[:, site]) ** 2 for n in range(11)]
        )
        for site, wait, weight in [(1, 3, 0.5), (4, 4, 0.2), (8, 6, 0.3)]
    )
    for mode in d["panels"].values():
        for panel in mode.values():
            c = panel["modes"]
            assert (abs(np.array(c["weights"]) - truth) <= c["error"]).all()
            assert c["singular_lower"] > 0.13
            assert c["held_B1"] < c["held_B1_bound"]


def test_independent_rotation_phases_and_distances():
    d = saved("rail_modes")
    raw = saved("rail_dials")
    x = np.array(saved("rail_motion")["survey"]["canonical"])
    u, v = x[1, :2]
    z = u * x[:, 1] - v * x[:, 2]
    phase = np.array(
        [
            raw["energy"]
            * (x[:, 0, None] * t + z[:, None] * np.array([1, -1]) * np.sqrt(1 - t * t))
            for t in (0.25, 0.5, 0.75)
        ]
    ).transpose(1, 0, 2)
    T = np.exp(1j * phase) * np.array(d["gain"])[None, :, None]
    for h, data in raw["panels"]["outward"].items():
        Z = 2 * np.array(data["calibrated"]) / raw["shots"] - 1
        assert np.max(abs(Z - np.stack([T.real, T.imag], axis=-1))) < d["raw_error"]
        D = np.array(d["panels"]["outward"][h]["geometry"]["squared"])
        assert (
            abs(D - ((x[:, None] - x[None, :]) ** 2).sum(axis=2)).max()
            < 300 * d["raw_error"]
        )
        assert d["panels"]["classes"][h]["three_heights"]["conditional_q"] is None
