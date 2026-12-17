"""Independent comparisons for calibrated current delays on the seven holders."""

import gzip
import json
from math import atanh, pi, sqrt

import numpy as np

from . import (
    flight,
    inside_overlap,
    inside_sky,
    meeting_source,
    meetings,
    one_colour,
    sky_mix,
    sky_pulses,
    sky_shells,
)
from .test_motion import same, saved


def test_signed_response_and_longitudinal_discrimination():
    # Independent convolution on the infinite log axis, without an FFT
    # or a spacetime formula. The twelve sky points can be checked directly.
    raw = inside_sky.read()
    contacts, registry = meetings.read()
    table = one_colour.counts(registry["fork"], "terminal")
    profile, _ = sky_pulses.settings(table)
    for bank, group in enumerate(raw["receivers"]):
        f = sky_pulses.gains(
            profile, sky_pulses.steps(contacts, bank), flight.spectrum()
        )
        t = np.array(raw["time"])[:, None]
        w = raw["width"]
        for (i, j), trace in zip(raw["pairs"], group["tapes"][0]["trace"], strict=True):
            u = t - np.log(f[i] / f[j])
            h = np.exp(-(u**2) / (4 * w * w)) / (2 * sqrt(pi) * w)
            direct = (-u * h / (2 * w * w * f[i] * f[j])).mean(axis=1)
            assert abs(direct - trace).max() < 1e-9
        assert np.max(abs(f[7] - (1 + f[0]) / 2)) < 1e-12
    result = inside_sky.run()
    same(result, saved("inside_sky"))
    assert result["coplanar_min_singular"] < 1e-9
    assert result["max_team_gap"] < 1e-10
    assert result["max_position_error"] < 1e-9
    assert result["AC_A_angle"] < 1e-9
    assert np.linalg.matrix_rank(np.array(result["mean_velocity_per_write"]), 1e-6) == 3
    t = {key: echo for key, _, echo, _ in result["clock_range"]}
    assert t["AC"] < 1 and t["A"] > 2
    for group in result["teams"]:
        first, *_, last = group["errors"]
        assert first["anchor_least_eigenvalue"] < -0.018 and first["positions"] is None
        assert first["max_central_echo_error"] > 0.07
        assert abs(last["anchor_gram_det"] - (1 - 1 / sqrt(5)) / 160) < 1e-10
        assert last["held_pairs"] == 24
        assert last["max_held_distance_error"] < 4e-9
        assert last["max_held_pulse_error"] < 4e-10
        assert last["motion_error"] < 2e-11


def test_clock_rescaling_changes_lapse_preserves_lags():
    raw = inside_sky.read()
    trace = np.array(raw["receivers"][0]["tapes"][-1]["trace"])
    q, mu, d = inside_sky.tables(raw, trace)
    i, j = np.array(raw["pairs"]).T
    alternative = trace * (q[i] * q[j])[:, None]
    other, shift, distance = inside_sky.tables(raw, alternative)
    assert min(q) < 0.53 and min(other) > 0.99999
    assert np.nanmax(abs(shift - mu)) < 1e-12
    assert np.nanmax(abs(distance - d)) < 1e-9
    # Recentring on B transports the same cut from off-centre to central.
    assert abs(q[1] - q[2]) > 0.13


def test_lottery():
    p = flight.spectrum()
    g = np.einsum("aij,bji->ab", p, p - p.conj()).real
    for i, pilot in enumerate(sky_mix.PILOT):
        weights, probs = sky_mix.mixture(pilot, g, 16)
        w, ideal = sky_pulses.rays(i, 16)
        target = np.einsum("aij,bji->ab", ideal, p - p.conj()).real
        assert abs(weights - w).max() < 1e-14
        assert abs(3 * probs @ g - target).max() < 1e-12
        assert probs.min() >= 0
    fresh = sky_mix.generate()
    raw = json.loads(gzip.decompress(sky_mix.FILE.read_bytes()))
    same(fresh, raw)
    r = sky_mix.run()
    same(r, saved("sky_mix"))
    assert r["team_gap"] < 1e-10
    for team in r["banks"]:
        assert team["matched_twelve"]["max_held_pulse_error"] > 1
        assert team["max_held_pulse_error"] < 9e-11
        assert team["rescaled_coordinate_error"] < 9e-11


def test_changing_origin_and_overlap():
    r = inside_overlap.run()
    same(r, saved("inside_overlap"))
    assert r["held"] == 18 and r["worst_held"] < 1e-13
    assert r["fixed_translation_error"] > 0.4
    assert r["both"] == ["ABCDEFG", "ABCDEFG", "ABCDFG", "BC", ""]
    assert r["marks"]["held_velocity_error"] < 1e-13
    assert abs(r["marks"]["fixed_origin_error"] - 1 / 12) < 1e-13
    # Read back the twelve delays for each proposed label. No frame fit.
    cues = np.array(r["cut_delays"])
    for bank, name in enumerate(["C", "B"]):
        for block, labels in zip(cues[bank], r[name], strict=True):
            avg = block.mean(axis=-1)
            length = np.linalg.norm(block - avg[:, None], axis=-1) / 2
            assert (
                "".join(
                    k
                    for k, m, x in zip("ABCDEFG", avg, length, strict=True)
                    if m - x > 1e-10
                )
                == labels
            )
    assert r["manifest_sha256"] == meeting_source.read()["manifest_sha256"]


def test_interior_and_rim():
    r = sky_shells.run()
    same(r, saved("sky_shells"))
    for row in r["trials"]:
        x = sky_shells.SETTINGS[row["slot"]]
        assert max(abs(np.array(row["radii"]) - x)) < 1e-8
        assert abs(row["rate"] ** 2 + x * x - 1) < 1e-9
        assert abs(row["round_trip"] - 2 * atanh(x)) < 1e-8
        assert abs(row["forward"] + row["back"] - row["round_trip"]) < 1e-11
        assert abs(row["timing_residual"]) < 4e-8
        assert min(row["forward"], row["back"]) > 0
    c = r["control"]

    def slope(x):
        return 2 * ((1 + c["quadratic"]) * (atanh(x) - x) - x**3 / 3)

    assert abs(c["outer_change"]) < 1e-14 and abs(slope(sqrt(0.5))) < 1e-14
    assert abs(c["inner_change"] - slope(0.5)) < 1e-14
    assert c["inner_change"] < -0.016 and c["volume_per_solid_angle"] > 0.0018


def test_rank_stability_at_fixed_sampling():
    # Allow each reported sample to move independently in either direction.
    # This tests the finite decision only. Quadrature and the continuum
    # hypothesis are distinct issues.
    raw = inside_sky.read()
    t = np.array(raw["time"])
    basis = np.column_stack([t, t**2 / 2, t**3 / 3])
    dt = t[1] - t[0]
    err = dt * np.abs(basis).sum(axis=0) * 1e-8
    for group in raw["receivers"]:
        for tape in (group["tapes"][0], group["tapes"][-1]):
            z = -np.asarray(tape["trace"]) @ basis * dt

            def value(i, j, z=z):
                return z[raw["pairs"].index([min(i, j), max(i, j)])]

            def q(i):
                c, a = value(2, 2)[0], value(i, i)[0]
                return np.sqrt(
                    (c + np.array([-1, 1]) * err[0]) / (a + np.array([1, -1]) * err[0])
                )

            lo, hi = np.zeros((2, 3, 3))
            for k, i in enumerate(inside_sky.ANCHORS):
                for l, j in enumerate(inside_sky.ANCHORS):
                    m, u, v = value(i, j)
                    assert m > err[0] and v > err[2]
                    small = max(0, abs(u) - err[1]) / (m + err[0])
                    big = (abs(u) + err[1]) / (m - err[0])
                    second = np.array(
                        [(v - err[2]) / (m + err[0]), (v + err[2]) / (m - err[0])]
                    )
                    sq = 3 * (
                        second - np.array([big, small]) ** 2 - 2 * raw["width"] ** 2
                    )
                    cosh = np.cosh(np.sqrt(np.maximum(sq, 0))) if i != j else np.ones(2)
                    hi[k, l], lo[k, l] = 1 - q(i) * q(j) * cosh
            radius = np.linalg.norm((hi - lo) / 2)
            centre = np.linalg.eigvalsh((hi + lo) / 2)[0]
            assert radius < 0.0001
            if tape["bearings"] == 12:
                assert centre + radius < -0.018
            else:
                assert centre - radius > 0.013
