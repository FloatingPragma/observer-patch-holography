"""Rank, offsets, radial controls and the actual measured angular signals."""

import json
import numpy as np
import pytest
from scipy.special import ndtr

from . import project, radius, sky, light
from .. import run


def test_profile_and_controls():
    # A distribution uniform in s gives one in every eigenspace.
    from scipy.integrate import quad

    for degree in [1, 2, 4.1, 7, 20.5]:
        g = quad(lambda r: (degree + 1) * r**degree, 0, 1)[0]
        assert g == pytest.approx(1.0, abs=1e-11)
    # A single layer in the comparison class cannot trigger a false
    # exclusion in the noise-free controls, even with varying gain.
    info = sky.window.read()[0]
    _, _, _, _, power, _, nu, _ = project.predictors(info)
    labels = np.searchsorted(project.CUTS, nu)
    gains = np.linspace(0.1, 4, len(power))
    for s in [0.8, 0.925, 1.0]:
        q = power * (1 + nu) * s**nu
        data = np.stack([q[:, labels == k].sum(1) * gains for k in range(6)], axis=1)
        for a, b in [(0, 3), (2, 5), (4, 5)]:
            result = radius.compare(a, b, power, nu, data)
            assert result["max_at_least"] <= s <= result["min_at_most"]
    data = np.stack([power[:, labels == k].sum(1) for k in range(6)], axis=1)
    assert radius.compare(0, 3, power, nu, data)["min_at_most"] < 1
    assert radius.compare(4, 5, power, nu, 0 * data)["max_at_least"] == 0


@pytest.mark.parametrize("panel", ["phase", "confirm"])
def test_stored_radius(panel):
    expected = json.loads((project.HERE / "limits.json").read_bytes())[panel]
    actual = radius.history(panel)
    assert actual["full"] == expected["full"]
    assert actual["long"] == expected["long"]
    assert 120 * ndtr(-4) < 0.004
    assert not actual["long"]["span_at_least"]
    assert (actual["full"]["span_at_least"] > 0.0624) == (panel == "confirm")
    assert actual["full"]["resolved"] == actual["full"]["unit_inside"] == 30
    for row, stored in zip(actual["tests"], expected["tests"], strict=True):
        for name in (
            "gains",
            "se",
            "ratio_min",
            "ratio_max",
            "min_at_most",
            "max_at_least",
        ):
            np.testing.assert_allclose(row[name], stored[name], atol=1e-7, rtol=0)


def test_raw_receiver_and_static_offsets():
    root = run.HERE / "phase"
    info, tape, _, _ = run.receive(project.KEYS["phase"], 1279, root)
    f = project.HERE / "observed" / "phase.npz"
    with np.load(f) as d:
        z = d["home1279"]
    actual, meta = project.measure(info, tape, True)
    assert meta["cuts"] == 271 and meta["pairs"] == 135
    np.testing.assert_allclose(actual, z, rtol=0, atol=1e-7)
    # No sign, closing, loop, initial or central unmatched report can enter.
    shifted = {k: tape[k] + np.sin(np.arange(tape[k].shape[1])) for k in ("lo", "hi")}
    for value in shifted.values():
        value[0] = np.nan
        value[136] = np.nan
    projected, _ = project.measure(info, shifted, False)
    np.testing.assert_allclose(projected, z, atol=1e-7, rtol=0)


@pytest.mark.parametrize("panel", ["phase", "confirm"])
def test_sky_and_independent_plane_check(panel):
    info, obs, path = sky.read(panel)
    actual = light.score(info, obs, path)
    expected = json.loads((project.HERE / "light.json").read_bytes())[panel]
    assert actual["moves"] == expected["moves"]
    keep, q, words = sky.source(info)
    dates = path[:, 0] - 1
    # Every actual contact has the recorded two incoming and two outgoing loads.
    np.testing.assert_array_equal(words[dates, path[:, 1], path[:, 3]], path[:, -1])
    np.testing.assert_array_equal(
        words[dates, path[:, 2], path[:, 4]], np.where(path[:, -1] == 12, 28, 30)
    )
    assert len(np.unique(path[:, [0, 1, 3]], axis=0)) == len(path)
    current = int(q[0].argmin())
    for i, (t, src, dst, k, j, c) in enumerate(path):
        assert src == current and dst in info["neighbors"][src]
        if c == 12:
            current = dst
        if i == len(path) - 1 or path[i + 1, 0] != t:
            assert q[t - 1 - keep[0], current] == -1
    z = sky.directions(info, True)
    np.testing.assert_allclose(z, sky.directions(info), rtol=0, atol=2e-14)
    vac = -(q < 0).astype(float) @ z
    plus = (q > 0).astype(float) @ z
    # Remove nuisance by least squares. Check separately via the
    # eigenvalues of the fitted response relative to its noise covariance.
    ctrl = np.column_stack((np.ones(len(q)), plus[:, :3]))
    residual = vac[:, :3] - ctrl @ np.linalg.lstsq(ctrl, vac[:, :3], rcond=None)[0]
    u, _ = np.linalg.qr(residual)
    angular = z[:, :3]
    spatial = 3 * angular - angular[np.array(info["neighbors"])].sum(axis=1)
    cov = 3 * angular.T @ spatial
    instrument = u.T @ obs[:, :3]
    values = np.linalg.eigvalsh(instrument @ np.linalg.solve(cov, instrument.T))
    assert values[0] ** 0.5 == pytest.approx(
        expected["dipole"]["plane"]["observed"][-1], abs=1e-9
    )
    assert actual["dipole"]["plane"]["excludes"] == (panel == "confirm")
    for name in ("dipole", "quadrupole"):
        for source in ("vacancy", "positive"):
            a = actual[name][source]
            assert a == pytest.approx(expected[name][source], abs=1e-9)
            assert a["unit_inside"] and a["static_excluded"] == (panel == "confirm")
    assert actual["optical"] == pytest.approx(expected["optical"], abs=1e-9)

    shifted = obs + np.arange(8)[None, :]
    altered = light.score(info, shifted, path)
    assert altered["optical"]["power_floor"] == pytest.approx(
        actual["optical"]["power_floor"]
    )
    # Withhold the vacancy response, including one arbitrary matrix
    # acting on the positive dipole. A known planar path must also pass.
    altered = plus.copy()
    altered[:, :3] = plus[:, :3] @ np.arange(9).reshape(3, 3)
    flat = light.score(info, altered, path)
    assert not flat["dipole"]["vacancy"]["static_excluded"]
    altered[:, :2] += vac[:, :2]
    assert not light.score(info, altered, path)["dipole"]["plane"]["excludes"]
    null = light.score(info, np.ones_like(obs), path)
    assert null["optical"]["power_floor"] == 0


def test_first_opening_archive_sky_recovery():
    info, tape, _, _ = run.receive(project.KEYS["phase"], 1279, run.HERE / "phase")
    _, obs, trace = sky.read("phase")
    independent, path = sky.meter(info, tape, True)
    np.testing.assert_array_equal(path, trace)
    np.testing.assert_allclose(independent, obs, atol=1e-8, rtol=0)
    keep, q, words = sky.source(info)
    t, i, j, k, slot, _ = path[0]
    damaged = words.copy()
    damaged[t - 1, j, slot] = 255
    with pytest.raises(ValueError, match="unmatched"):
        sky.follow(damaged, tape["lab"], int(keep[0]), q.argmin(axis=1))


def test_finite_angular_calibration():
    info = sky.window.read()[0]
    xyz = sky.directions(info)[:, :3]
    # Homogeneous extensions are equivalent after removing radial gradient.
    x, y, z = xyz.T
    n = len(x)
    grad = np.zeros((n, 8, 3))
    grad[:, :3] = np.eye(3)
    scale = np.sqrt(3)
    grad[:, 3, [0, 1]] = scale * np.stack([y, x], axis=1)
    grad[:, 4, [1, 2]] = scale * np.stack([z, y], axis=1)
    grad[:, 5, [0, 2]] = scale * np.stack([z, x], axis=1)
    grad[:, 6, [0, 1]] = scale * np.stack([x, -y], axis=1)
    grad[:, 7, 2] = 3 * z
    tangential = grad - np.einsum("nma,na->nm", grad, xyz)[:, :, None] * xyz[:, None, :]
    basis = tangential * light.C[None, :, None]
    gram = np.einsum("nma,nka->mk", basis, basis) * (4 * np.pi / n)
    np.testing.assert_allclose(gram, np.eye(8), rtol=0, atol=1e-13)
    assert np.max(abs(np.einsum("nma,na->nm", basis, xyz))) < 1e-13
    # Removing angular coverage must fail orthonormality.
    assert (
        np.linalg.norm(
            gram
            - (4 * np.pi / n)
            * np.einsum("nma,nka->mk", basis[: n // 2], basis[: n // 2])
        )
        > 1
    )
