"""Independent calculations from the preparation key, opened after inference."""

import numpy as np
import pytest

from . import seam_count as reader
from . import seam_count_source as source
from .test_motion import same, saved


def test_replay():
    same(reader.make(), saved("seam_count"))
    raw, old = source.make(), saved("seam_count_source")
    for name, panel in raw["panels"].items():
        for row, stored in zip(panel, old["panels"][name], strict=True):
            # Allow quadrature roundoff before multinomial sampling.
            assert (
                np.max(abs(np.array(row.pop("draws")) - stored.pop("draws")))
                / raw["shots"]
                < 2e-10
            )
    assert raw == old


def key():
    a = source.inputs()
    p = a[:, 0].real ** 2
    hit = 1 - 0.5 * p
    z = np.conj(a[:, :1]) * a[:, 1:] / np.sqrt(2) / hit[:, None]
    return -z.imag, z.real, hit


def test_direct_moments_and_counts():
    x, v, h = key()
    d = saved("seam_count_source")
    for k, y in d["panels"].items():
        q = reader.fit([s for s in y if s["role"] == "training"], d["shots"], k)
        s = np.array([1, 1, 1]) if k == "L" else np.array([-1, 1, 1])
        for j, (col, expected) in enumerate(
            [("initial_offsets", x), ("velocities", v)]
        ):
            assert (
                np.max(abs(np.array(q[col]) * s - expected)) < q["component_radii"][j]
            )
        for a in y:
            t = (a["mark_128"] - source.SHIFT[k]) / 128
            ray = s * np.array(a["axis"]) / np.linalg.norm(a["axis"])
            i, r = reader.row(t)
            b = (i * x + r * v) @ ray
            p = (
                np.column_stack(
                    (np.ones(len(h)), h * (1 + b) / 2, h * (1 - b) / 2, 1 - h)
                )
                / np.e
            )
            ideal = np.column_stack((p, 1 - 2 / np.e + np.zeros(len(h))))
            E = source.effects(t, tuple(ray), n=400)
            via_modes = source.sectors(E, source.inputs())
            assert np.max(abs(via_modes - ideal)) < 1e-11
            assert np.max(abs(ideal - np.array(a["draws"]) / d["shots"])) < reader.EPS


def test_ambiguity_and_held_reading():
    x, v, h = key()
    # Different speeds at an identical centre. A one-mark reconstruction at
    # zero cannot discriminate these preparations, including the hit rates.
    pair = np.where(abs(v[:, 2]) > 0.49)[0]
    assert len(pair) == 2
    i, j = pair
    assert np.array_equal(x[i], x[j]) and h[i] == h[j] and v[i, 2] * v[j, 2] < 0
    assert abs(reader.row(1)[1] * (v[i, 2] - v[j, 2])) > 1
    d = saved("seam_count_source")
    y = d["panels"]["R"]
    q = reader.fit(y, d["shots"], "R")
    # Swap the two bins on a held direction.
    row = y[-1]["draws"][i]
    row[1], row[2] = row[2], row[1]
    with pytest.raises(AssertionError):
        reader.verify(y, d["shots"], "R", q)


def test_six_parameters():
    a = saved("seam_count")
    assert a["consensus"]["min_launch_and_velocity_singular_value"] > 0.31
    assert a["consensus"]["max_velocity_gap"] < 1.32e-5
    assert a["consensus"]["max_position_gaps"]["5"] < 5.61e-5
    for t in a["teams"].values():
        assert t["checks"]["held"] == 126
        assert t["checks"]["normal_reflection_excluded"] == 16
        assert t["checks"]["stationary_excluded"] == 16
