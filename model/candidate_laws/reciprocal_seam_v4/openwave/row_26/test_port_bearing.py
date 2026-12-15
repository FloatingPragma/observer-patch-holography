"""Why only a small subset of gateway pairs returns a transverse reading."""

import json

import numpy as np

from ... import source
from ...cell import port_service

PHI = (1 + np.sqrt(5)) / 2
# Full mixed, full changing axis, both, enrolled total, enrolled mixed, both.
COUNTS = (
    (16, 12, 8, 105, 14, 8),
    (32, 24, 8, 409, 25, 7),
    (64, 52, 0, 1671, 56, 0),
    (136, 104, 16, 6789, 124, 15),
)


def unit(x):
    return x / np.linalg.norm(x, axis=-1, keepdims=True)


def dot(a, b):
    return np.sum(a * b, axis=-1)


def seed():
    # Only the historical board literals, independent of any candidate dynamics.
    path = (
        source.RUNS.parents[1]
        / "mamenas_visser/openwave/gravity_geometry/row28_level/level202_gateway"
    )
    assert (
        source.digest(path / "reference/boards.py.txt")
        == "14186325d771bd8c76a0d15497277a421a4aa117ea9494a63fb15600e2c29728"
    )
    assert (
        source.digest(path / "inputs.json")
        == "8dfb7c380f5dbb6809ea80bba1da13de719d22f578297a3c9183b191eaa5b479"
    )
    raw = json.loads((path / "inputs.json").read_bytes())["geometric_literals"]
    v = np.array(raw["BASE_VERTICES"], float)
    v[abs(v) == 2] *= PHI / 2
    return v, unit(v)[np.array(raw["BASE_FACES"])]


def refine(t):
    mid = unit(t + np.roll(t, -1, axis=1))
    corners = np.stack([t, mid, np.roll(mid, 1, axis=1)], axis=2)
    return np.concatenate([corners, mid[:, None]], axis=1).reshape(-1, 3, 3)


def wiring(level):
    index = source.RUNS / "manifest.json"
    assert (
        source.digest(index)
        == "dd98ef3fee08a642666aa16e93f2113458f986dc3bd88e3c99f010314e80107a"
    )
    data = json.loads(index.read_bytes())
    assert data["release"] == "20261203-electric-seams-v1"
    row = next(
        r for r in data["runs"] if r["level"] == level and r["seed"] == 2026120113
    )
    path = source.RUNS / row["archive"]
    assert source.digest(path) == row["archive_sha256"]
    with np.load(path, allow_pickle=False) as z:
        peer, back, port, raw = [
            z[k] for k in ("neighbors", "reverse", "mouths", "primary_rows")
        ]
        names = z["first_receipts"][0] != 65535
    assert np.all(peer[peer, back] == np.arange(len(peer))[:, None])
    offers = (raw[:, 7, None] >> np.arange(3)) & 1
    enrolled = names[:, None] & (offers == 1) & (offers[peer, back] == 1)
    assert np.array_equal(enrolled, enrolled[peer, back])
    return peer, back, port, enrolled


def test_two_gateway_classes():
    v, t = seed()
    # A separate colour comparison fixes the sign convention (8 minus 9).
    rays = np.asarray(port_service())[:, :3, :3]
    gram = np.einsum("iab,jba->ij", rays, rays - rays.conj()).real
    pilot = (gram[:, 8] - gram[:, 9]) / np.sqrt(2 - 2 * gram[8, 9])
    np.testing.assert_allclose(pilot, -unit(v)[:, 2], atol=1e-13, rtol=0)
    for level, expected in enumerate(COUNTS, 1):
        t = refine(t)
        peer, back, port, enrolled = wiring(level)
        n = unit(t.sum(axis=1))
        polar = abs(n[:, 2]) > 0.9
        assert np.min(abs(abs(n[:, 2]) - 0.9)) > 2e-5
        axis = np.eye(3)[np.where(polar, 0, 2)]
        east = unit(np.cross(axis, n))
        north = np.cross(n, east)
        delta = n[peer] - n[:, None]
        d = np.linalg.norm(delta, axis=2)
        assert d.min() > 0.037 and d.max() < 0.36
        direction = unit(delta)
        x, y, z = [dot(direction, w[:, None]) for w in (east, north, n)]
        np.testing.assert_allclose(z, -d / 2, atol=2e-14, rtol=0)
        scores = np.stack([x, y, z], axis=-1) @ v.T
        assigned = np.take_along_axis(scores, port[:, :, None], axis=2)[:, :, 0]
        np.testing.assert_allclose(assigned, scores.max(axis=2), atol=2e-14, rtol=0)
        assert np.all(np.diff(np.sort(port, axis=1), axis=1) > 0)
        margin = (PHI - 1) * abs(x) - PHI * abs(y) + d / 2
        assert abs(margin).min() > 0.0012
        high = np.isin(port, [8, 10])
        assert np.array_equal(high, margin > 0)
        mixed = high != high[peer, back]
        height = (unit(v)[port, 2] - unit(v)[port[peer, back], 2]) / 2
        np.testing.assert_allclose(
            abs(height), mixed / (2 * np.sqrt(1 + PHI**2)), atol=1e-15
        )

        # Unique positive root of the score equation, after squaring.
        a, b = PHI - 1, PHI
        threshold = (
            -a * d / 2 + b * np.sqrt((a * a + b * b) * (1 - d * d / 4) - d * d / 4)
        ) / (a * a + b * b)
        s = np.linalg.norm(np.cross(axis, n), axis=1)
        bearing = abs(dot(np.cross(n[:, None], n[peer]), axis[:, None])) / d
        diff = bearing - s[:, None] * threshold
        assert np.array_equal(diff > 0, high)
        reset = polar[:, None] != polar[peer]
        np.testing.assert_allclose(
            bearing[~reset], bearing[peer, back][~reset], atol=1e-13
        )
        same_mixed = mixed & ~reset
        width = threshold * abs(s[:, None] - s[peer])
        assert np.all(abs(diff[same_mixed]) < width[same_mixed])
        assert np.all(width[~reset] <= d[~reset])
        if level == 2:
            assert np.any(width[reset] > d[reset])
        assert np.all((s[:, None] < s[peer])[high & mixed & ~reset])
        assert np.all(~reset | (abs(abs(n[:, 2, None]) - 0.9) <= d))
        unique = np.arange(len(n))[:, None] < peer
        got = tuple(
            np.count_nonzero(unique & mask)
            for mask in (
                mixed,
                reset,
                mixed & reset,
                enrolled,
                enrolled & mixed,
                enrolled & mixed & reset,
            )
        )
        assert got == expected
        if level == 2:
            row = np.flatnonzero(peer[291] == 290).item()
            assert not reset[291, row]
            assert (port[291, row], port[290, back[291, row]]) == (3, 10)
            np.testing.assert_allclose(
                [diff[291, row], diff[290, back[291, row]]],
                [-0.00989824, 0.03339700],
                atol=1e-8,
                rtol=0,
            )
            assert enrolled[291, row] and mixed[291, row]

        # Control: transport the source frame by the minimal rotation to its peer.
        # Rodrigues' formula on each tangent vector, no far-end fit.
        def transported(w):
            tangent = w[:, None]
            return tangent - (dot(tangent, n[peer]) / (1 + dot(n[:, None], n[peer])))[
                :, :, None
            ] * (n[:, None] + n[peer])

        np.testing.assert_allclose(dot(-direction, transported(east)), -x, atol=1e-13)
        np.testing.assert_allclose(dot(-direction, transported(north)), -y, atol=1e-13)
