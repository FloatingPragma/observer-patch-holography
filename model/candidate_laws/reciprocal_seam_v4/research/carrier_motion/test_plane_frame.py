"""Independent checks of pulse normalization, boosts, timing and controls."""

from itertools import product

import numpy as np
import pytest
from scipy.special import roots_legendre

from . import plane_frame as f
from . import plane_frame_source as s
from . import plane_source as pulse


def test_replay_and_controls():
    assert s.make() == f.read("plane_frame_source")
    out = f.make()
    assert out == f.read("plane_frame")
    assert len(out["held_out"]) == 7
    for r in out["held_out"]:
        assert r["predicted_complex"] == 30
        assert r["wrong_smearing_rejected"] == 30
        assert r["zero_temporal_origin_rejected"] == 30
        assert r["flipped_normal_rejected_odd"] == 15


def test_inverse_truth():
    out = f.read("plane_frame")
    velocity = [0.2, 0.4, 0.4]
    for axis, truth in enumerate(velocity):
        for cal in [out["recovered"]["L"], out["directed"]]:
            low, high = cal["velocity"][axis]
            assert low < truth < high and high - low < 1e-10
    u = np.array([1, 2, 2]) / 3
    boost = np.eye(4)
    boost[0, 0] = 1.25
    boost[1:, 1:] += 0.25 * np.outer(u, u)
    boost[0, 1:] = boost[1:, 0] = 0.75 * u
    axes = np.eye(4)
    axes[1:3, 1:3] = np.array([[-1, 2], [2, 1]]) / np.sqrt(5)
    axes[3, 3] = -1
    trans = boost @ axes
    origin = np.array([1.5, 0.5, -0.25, 0.75]) + boost @ np.array([0, 0.75, -0.25, 0])

    def encloses(bounds, x):
        b = np.array(bounds)
        assert np.all(b[..., 0] < x) and np.all(x < b[..., 1])

    for h, d, m in [
        ("L", origin, trans),
        ("R", np.linalg.solve(trans, -origin), np.linalg.inv(trans)),
    ]:
        r = out["recovered"][h]
        encloses(r["proper_interval_per_write"], 1 / s.WRITES[h])
        encloses(r["other_mark_at"], d)
        encloses(r["columns"], m.T)
        encloses(r["width_estimate_of_first_column"], m[:, 0])
    for row in out["held_out"]:
        xy, alpha, beta, g, age, _ = pulse.schedule()[row["launch"]]
        transmitted = np.array([alpha - 1 / 8192, *beta, g])
        moving = np.linalg.solve(trans, transmitted)
        encloses(row["R_velocity"], moving[1:] / moving[0])
        start = np.linalg.solve(trans, np.array([-age, *xy, 0]) - origin)
        for dt, p in zip(s.DELAYS, row["matched_events"], strict=True):
            centre = start[1:] + (dt - start[0]) * moving[1:] / moving[0]
            encloses(p["R_centre"], centre)
            encloses(p["L_event"], origin + trans @ np.array([dt, *centre]))


def test_bad_odd_and_clock():
    src = f.read("plane_source")
    for mode in ["odd", "lag"]:
        data = f.read("plane_frame_source")
        if mode == "odd":
            row = data["cross"]["L"][0]
            row["sender_odd"] = [-n for n in row["sender_odd"]]
        else:
            data["local"]["R"]["pilots"]["lag"] *= 2
        with pytest.raises(AssertionError):
            cal, frames, _, sigma = f.both(src, data)
            f.score(src, data, cal, frames, sigma)


def test_independent_spectral_integral():
    # Integrate the two branches ±q/E of the planar spectral density
    # separately. Radial moments give lambda^-2 and 2 lambda^-3.
    dirs, weight = roots_legendre(96)
    phi = np.arange(192) * (2 * np.pi / 192)
    angles = np.sqrt(1 - dirs**2)[:, None] * np.exp(1j * phi[None, :])

    def pair(a):
        t, x, y, z = np.array(a, float)
        return t - x * angles.real - y * angles.imag - z * dirs[:, None]

    def mean(x):
        return (weight * x.mean(axis=1)).sum() / 2

    def physical(z, h, kind):
        return complex(*z) * pulse.SCALE[kind] / pulse.DIGITS / pulse.REFERENCE[h]

    data = f.read("plane_frame_source")
    worst = 0
    for a, b in [("L", "R"), ("R", "L")]:
        _, left = s.apparatus(a)
        _, right = s.apparatus(b)
        base = (1 - 1 / 8192) * pair(left[0]) + pair(right[0]) / 8192
        for i, j in product(range(4), repeat=2):
            y = pair(s.event(b, *s.CROSS[i]))
            x = pair(s.event(a, *s.CROSS[j]))
            inv = 1 / (base + 1j * (y - x))
            row = data["cross"][a][i]
            worst = max(worst, abs(mean(inv**2) - physical(row["scalar"][j], b, 0)))
            if i == 0:
                target = -2j * pulse.ORIENT[b] * mean(pair(right[3]) * inv**3)
                worst = max(worst, abs(target - physical(row["receiver_odd"][j], b, 1)))
            if j == 0:
                target = 2j * pulse.ORIENT[a] * mean(pair(left[3]) * inv**3)
                worst = max(worst, abs(target - physical(row["sender_odd"], b, 0)))
    assert worst < 1e-9
    # Withhold one tilted packet as well. No reciprocal-kernel formula.
    _, right = s.apparatus("R")
    xy, alpha, beta, g, age, amp = pulse.schedule()[0]
    base = pair([alpha - 1 / 8192, *beta, g]) + pair(right[0]) / 8192
    for i in range(5):
        inv = 1 / (base + 1j * (pair(s.event("R", i, 0)) - pair([-age, *xy, 0])))
        a, b = data["held"]["0"][0][i]
        assert abs(amp * mean(inv**2) - physical(a, "R", 0)) < 1e-9
        derivative = -2j * amp * pulse.ORIENT["R"] * mean(pair(right[3]) * inv**3)
        assert abs(derivative - physical(b, "R", 1)) < 1e-9


def test_constant_phase_between_labs():
    # Inject unknown relative quadrature conventions on the same tags.
    # The mixed reciprocal difference is a positive multiple of 1/phase.
    data = f.read("plane_frame_source")
    old = f.read("plane_source")
    digits = old["digits"]
    for a, b, sgn in [("L", "R", 1), ("R", "L", -1)]:

        def rotate(z, sgn=sgn):
            x, y = z

            def near(n):
                return (n + 2) // 5

            return [near(3 * x - 4 * sgn * y), near(3 * y + 4 * sgn * x)]

        rows = data["cross"][a]
        for row in rows:
            row["scalar"] = list(map(rotate, row["scalar"]))
            row["sender_odd"] = rotate(row["sender_odd"])
            row["receiver_odd"] = list(map(rotate, row["receiver_odd"]))
        left = f.pulse.calibrate(data["local"][a], digits)
        right = f.pulse.calibrate(data["local"][b], digits)
        gain, odd = right[:2]
        phase = sum(
            (-1) ** (i + j) * gain / f.pulse.raw(rows[i]["scalar"][j], digits)
            for i, j in product(range(2), repeat=2)
        )
        correction = abs(phase) / phase
        d, frame, _ = f.infer(
            rows,
            f.axes(left, s.WRITES[a]),
            f.axes(right, s.WRITES[b]),
            gain * correction,
            odd * correction,
            digits,
            f.iv.mpf(1) / 8192,
        )
        assert 1.25 in frame[0][0]
        assert (1.5625 if a == "L" else -1.5) in d[0]
