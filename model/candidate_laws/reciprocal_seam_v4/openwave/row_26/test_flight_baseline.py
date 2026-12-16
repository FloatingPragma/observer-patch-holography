"""Derive the held shift directly from stop frequencies in two clock-compatible frames."""

import json
from math import ceil

import numpy as np
import pytest

from . import flight_baseline as f

DATA = json.loads(f.BEACONS.read_text())
EXAMPLES = json.loads(f.BEACONS.with_name("elevation.json").read_text())
SAVED = json.loads(f.OUT.read_text())


def test_replay_and_brackets():
    fresh = f.report()
    for key in (
        "scope",
        "beacon_sha256",
        "manifest_sha256",
        "reference_arms",
        "delay_per_tick",
        "N",
        "bounds",
    ):
        assert fresh[key] == SAVED[key]
    assert EXAMPLES["receipt_sha256"] == fresh["beacon_sha256"]
    for key in ("blank", "E"):
        assert fresh[key] == pytest.approx(SAVED[key], abs=1e-10, rel=0)
    for name, row in fresh["shifts"].items():
        for key, value in row.items():
            assert value == pytest.approx(
                SAVED["shifts"][name][key], abs=1e-17, rel=1e-11
            )
    assert f.bounds(DATA)["projection_floor"] > 0.037
    assert f.bounds(DATA)["shape_bounds"][0] > 2.777


def placement(angles, twice):
    out = {}
    for entry, h, t in zip(DATA["beacons"], angles, twice, strict=True):
        a, b = np.deg2rad([entry["degrees"], h])
        out[entry["face"]] = (
            t / 2 * np.array([np.cos(a) * np.cos(b), np.sin(a) * np.cos(b), np.sin(b)])
        )
    return out


def vectors(x):
    return {k: v / np.linalg.norm(v) for k, v in x.items()}


def raw(radius, cosine):
    # Uniform axial coordinate, azimuthally averaged signed density 2 u·nu.
    sky = f.rim.sky
    _, contrast = sky.signs(0)
    result = 0
    for m, weight in ((15 / 32, 17 / 32), (17 / 32, -15 / 32)):
        mu = (sky.EDGES - m) / radius
        assert mu[0] < -1 and mu[-1] > 1
        edges = np.clip(mu, -1, 1)
        mid = (edges[1:] + edges[:-1]) / 2
        result += weight * cosine * ((np.diff(edges) * mid) @ contrast)
    return f.transfer() * result


def test_two_range_reconstructions_and_common_reflections():
    tilted = placement(
        EXAMPLES["supplied_elevation_degrees"], EXAMPLES["supplied_double_range"]
    )
    planar = {
        face: np.array(p) / 8
        for face, p in zip(
            EXAMPLES["faces"],
            EXAMPLES["alternative_positions_times_eight"],
            strict=True,
        )
    }
    lo, hi = SAVED["shifts"]["four"]["absolute_bounds"]
    readings = []
    for x in (tilted, planar):
        e = vectors(x)
        x[127] = np.zeros_like(x[115])
        for row in DATA["pairs"]:
            a, b = row["ports"]
            assert ceil(2 * np.linalg.norm(x[a] - x[b])) == row["both_counts"]
        axis = (e[40] - e[115]) / 2
        for face, sign in ((45, -1), (47, 1)):
            r = float(f.SCALE) * np.linalg.norm(x[face])
            for u in (axis, axis / np.linalg.norm(axis)):
                c = u @ e[face]
                assert sign * c > SAVED["bounds"]["projection_floor"]
                assert c == (-u) @ (-e[face])
                rate = raw(r, c)
                assert lo < sign * rate < hi
                assert raw(r, -c) == -rate
                pred = (
                    f.transfer()
                    * SAVED["blank"] ** 2
                    * SAVED["E"]
                    * c
                    / (32 * f.rim.N**2 * r**2)
                )
                assert rate == pytest.approx(pred, abs=2e-17, rel=0)
        readings.append(
            [raw(float(f.SCALE) * np.linalg.norm(x[j]), axis @ e[j]) for j in (45, 47)]
        )
    np.testing.assert_allclose(
        readings,
        np.array([[-3.86884, 6.74998], [-4.61452, 6.69171]]) * 1e-8,
        rtol=0,
        atol=5e-14,
    )


def test_hidden_delays_can_reverse_both_without_changing_azimuth():
    x = placement([25, -25, 25, -25, 0], [1.8] * 5)
    e = vectors(x)
    x[127] = np.zeros(3)
    for row in DATA["pairs"]:
        a, b = row["ports"]
        direct = 2 * np.linalg.norm(x[a] - x[b])
        assert direct < row["both_counts"]  # nonnegative link-dependent waits suffice
    axis = (e[40] - e[115]) / 2
    assert axis @ e[45] > 0 > axis @ e[47]
    assert 0.052 < 0.9 * float(f.SCALE) < 0.33
