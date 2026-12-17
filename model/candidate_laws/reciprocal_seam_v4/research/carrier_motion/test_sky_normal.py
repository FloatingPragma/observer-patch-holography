"""Direct checks on phase counts, charge changes and first activities."""

import json
from fractions import Fraction as F

import numpy as np

from . import sky_normal as s
from .test_motion import same, saved


def test_replay_and_opposite_polarities():
    out = saved("sky_normal")
    same(json.loads(json.dumps(s.make())), out)
    assert out["count"] == 2424 and out["failure"] < 5e-19
    for v in out["receivers"].values():
        assert v["error"] < 3.14e-6 and v["polarity_error"] < 4.3e-6
        assert F(v["minor"]) ** 2 == F(1, 6561**2)
        assert v["max_normal"] < 7.56e-6 and v["peak_plane"] > 0.38
        assert s.so.peak(np.array(v["deposit_normal"]) - 1 / (3 * s.so.C)) < 8e-6
        assert v["singular_values"][1] > np.sqrt(6) * s.RADIUS / np.sqrt(1 - 2 * s.so.G)
        direct = np.array(v["signed"])[1:3, :2]
        err = s.RADIUS * abs(direct).sum() + 2 * s.RADIUS**2
        assert abs(np.linalg.det(direct)) > err


def test_activity_per_full_star():
    for w in saved("sky_bearing_tapes")["windows"]:
        first = w["root"]
        for a in (first, w["next"]):
            adjacent = sorted(
                x if y == a else y for x, y, *_ in w["pilots"] if a in (x, y)
            )
            for label in ("pulse", "reversal"):
                _, arm = s.bearing.readings(w, label)

                def onset(rows):
                    return next(n for n, row in enumerate(rows, 1) if any(row))

                shifts = [onset(arm[b]) - onset(arm[a]) for b in adjacent]
                assert shifts == [0, 0, -1 if a == first else 1]


def test_gain_and_common_product():
    # No unwrapping. Compare unit phasors and a separately propagated
    # analytic Gaussian visibility on each aperture.
    tape = saved("sky_normal_tapes")

    def z(raw):
        x, y = 2 * np.array(raw).T / s.N - 1
        return x + 1j * y

    for w in saved("sky_bearing_tapes")["windows"]:
        C = np.array([r for x, y, r, h in w["pilots"]], float)
        K = C.T @ C
        h = np.eye(10)
        step = np.block([[h - K / 9, h / 3], [-K / 3, h]])
        for a in (w["root"], w["next"]):
            d = tape["receivers"][str(a)]
            near = C[[k for k, (x, y, *_) in enumerate(w["pilots"]) if a in (x, y)]]
            for t, rec in enumerate(d["stops"], 1):
                basis = near @ np.linalg.matrix_power(step, t)[:10]
                variance = 9 * np.sum(basis * basis, axis=1)
                expected = np.exp(-2 * s.ALPHA**2 * variance)
                for pre in ("", "out_"):
                    base = z(rec[pre + "base"])
                    pulse = z(rec[pre + "pulse"])
                    assert s.so.peak(abs(base) - expected) < 3e-7
                    assert s.so.peak(abs(pulse) - expected) < 3e-7
                    assert abs(np.prod(pulse / base) - 1) < 2e-6


def test_phase_controls_and_combined_allowance():
    """Count independent bins once even when a reference is reused."""
    tape = saved("sky_normal_tapes")
    summary = saved("sky_normal")
    total = 0
    for owner, d in tape["receivers"].items():
        total += np.size(d["no_wait"])
        for stop in d["stops"]:
            total += sum(np.size(v) for v in stop.values())
        # Rotate every fringe by its own stable quarter turn, exchanging the
        # two quadratures and changing one sign. All inferred readings agree.
        original = summary["receivers"][owner]

        def turn(rows):
            return [[s.N - y, x] for x, y in rows]

        d["no_wait"] = [turn(v) for v in d["no_wait"]]
        for stop in d["stops"]:
            for key, raw in stop.items():
                stop[key] = [turn(v) for v in raw] if key == "deposits" else turn(raw)
        stock = saved("sky_orient_tapes")
        P = s.so.axes(stock)[0][stock["receivers"][owner]["slots"]]
        rotated = s.read(d, P)
        assert s.so.peak(np.asarray(rotated["signed"]) - original["signed"]) < 1e-11
        assert (
            s.so.peak(
                np.asarray(rotated["deposit_response"]) - original["deposit_response"]
            )
            < 1e-11
        )
    assert total == summary["count"]
