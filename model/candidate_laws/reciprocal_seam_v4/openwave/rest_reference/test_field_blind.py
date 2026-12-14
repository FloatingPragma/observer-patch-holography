"""Independent checks of phase, occupancy and field blindness."""

import json
from pathlib import Path

import numpy as np

from . import field_blind as f


def test_readings():
    earlier = json.loads(Path(f.__file__).with_suffix(".json").read_bytes())
    now = f.read()
    for key in now:
        if key in ("layers", "release"):
            assert now[key] == earlier[key]
            continue
        if key in (
            "impulses",
            "odd_rates",
            "absolute_rest_energy",
            "manifest_sha256",
            "archive_sha256",
        ):
            continue
        np.testing.assert_allclose(now[key], earlier[key], atol=2e-12, rtol=0)
    assert now["archive_sha256"] == earlier["archive_sha256"] == f.step.DIGEST
    assert now["manifest_sha256"] == earlier["manifest_sha256"] == f.step.PIN
    for trial in [now, earlier]:
        assert trial["absolute_rest_energy"] is None
        for n, (x, y) in enumerate(trial["receiver_288"]):
            np.testing.assert_allclose(
                6 * np.array([x, y]) - 1,
                [np.cos(np.pi * (n // 2) / 2), np.sin(np.pi * (n // 2) / 2)],
                atol=1e-12,
                rtol=0,
            )
        shifts = np.array([0, -1, 1, -1, 1, 0])
        for row in trial["impulses"]:
            np.testing.assert_allclose(
                6 * np.array(row["occupancy"]) - 1,
                shifts * np.sin(row["pitch"]),
                atol=1e-12,
                rtol=0,
            )
            assert abs(row["shift"] - np.sin(row["pitch"]) / 3) < 1e-12
        assert trial["odd_rates"][0] == [[0, 0], [0, 0, 0]]
        np.testing.assert_allclose(
            trial["odd_rates"][1][1], [1 / 3] * 3, atol=1e-12, rtol=0
        )
        assert (
            0.0187 < trial["third_forecast"] - trial["frequency_readings"][2] < 0.0188
        )


def test_complete_incidence_and_motion():
    c, s, ix, _, _, indices, control = f.setup()
    for j in indices:
        assert not c.sides[j] or sum(sign for _, sign in c.sides[j]) == 0
        assert not any(j in face for face in c.curl)
    assert len({face for face, _ in c.sides[control]}) == 2
    update = sum(1 / float(c.areas[k]) for k, _ in c.sides[control]) / 9
    assert 0.0455 < update < 0.0456
    for x, phase in [(np.ones(6), 1), (f.SIGNS, -1j)]:
        z = np.zeros(6, complex)
        z[ix] = x / np.sqrt(6)
        for t in range(10):
            final = s.evolve(t, z)
            np.testing.assert_allclose(final, z * phase ** (t // 2), atol=1e-12, rtol=0)
            np.testing.assert_allclose(abs(final) ** 2, 1 / 6, atol=1e-12, rtol=0)
    assert np.all(np.array(s.fluxes) == 0)
    # Copy the occupied address and ignore it. All phase preparations give uniform.
    out = np.array([abs(s.evolve(1, v)) ** 2 for v in np.eye(6)]).mean(axis=0)
    np.testing.assert_allclose(out, 1 / 6, atol=1e-12, rtol=0)
    x = np.array([1, 0, 1j, 0, 1j, 0]) / np.sqrt(3)
    for n in range(1, 6):
        normal = s.evolve(n, x)
        shifted = s.evolve(n, x * np.exp(-1j * n * 0.17))
        np.testing.assert_allclose(
            np.outer(normal, normal.conj()),
            np.outer(shifted, shifted.conj()),
            atol=1e-12,
            rtol=0,
        )
