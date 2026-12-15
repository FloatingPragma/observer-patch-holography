"""Two local pulse intervals and the sending observer's round trip.

Analytic controls, with both clocks integrated on their own paths.
No v4 proper clock, ranging or gravitational measurements are assumed.
"""

from pathlib import Path
import json
import numpy as np
from scipy.integrate import solve_ivp

OUT = Path(__file__).with_suffix(".json")
RADII = (0.25, 0.375, 0.5)
MODES = ("quiet", "lapse_and_volume", "reversed", "time_only")


def profiles(r, t, mode):
    """Log lapse and log radial length variations. Time here labels the control."""
    width = 1 / (r * (1 - r * r))
    if mode == "quiet":
        return 0.0, 0.0
    if mode == "time_only":
        return 0.0, t / (r * r)
    if mode == "lapse_and_volume":
        return -width, width
    if mode == "reversed":
        return -width + 2 / r - 2 * np.arctanh(r), width
    raise ValueError(mode)


def intervals(r, h, mode, drive, x_scale=1.0, y_scale=1.0):
    """Simulate two nearby bounces at Y. The receiver never reports chart time."""

    def path(x, t):
        f, w = profiles(x, t, mode)
        return np.exp(drive * (w - f)) / (1 - x * x)

    # Static lapse profiles in these controls. Proper intervals at each
    # observer use that observer's lapse. The time-only control varies F.
    def rate(x):
        return np.sqrt(1 - x * x) * np.exp(drive * profiles(x, 0, mode)[0])

    times = h * np.array([-0.5, 0.5])

    def end(sign):
        result = solve_ivp(
            lambda x, t: sign * path(x, t),
            (r + h, r),
            times,
            method="DOP853",
            rtol=1e-12,
            atol=1e-16,
        )
        assert result.success
        return result.y[:, -1] * rate(r) * x_scale

    sent, back = end(1), end(-1)
    bounce = times * rate(r + h) * y_scale
    return np.array(
        [
            sent[1] - sent[0],
            bounce[1] - bounce[0],
            back[1] - back[0],
            (back - sent).mean() / 2,
        ]
    )


def infer(r, h, minus, plus, step):
    sent, bounce, back, echo = np.log(plus / minus) / (2 * step)
    q2 = 1 - r * r
    j = (bounce - (sent + back) / 2) / h
    mass = r * q2 * echo
    return dict(
        echo=float(echo),
        clock=float(j),
        spatial=float(mass),
        pressure_check=float(r * q2 * j - (1 - 3 * r * r) * echo),
        force_r2=float(r * r * (q2 * j + 2 * r * echo)),
        outgoing_only=float(r * r * (q2 * (bounce - sent) / h + 2 * r * echo)),
    )


def trial(r, h, mode, step=1e-4, scales=(1.0, 1.0)):
    return infer(
        r, h, *(intervals(r, h, mode, d, *scales) for d in (-step, step)), step
    )


def report():
    results = []
    for mode in MODES:
        for r in RADII:
            a, b = (trial(r, h, mode) for h in (0.002, 0.001))
            results.append(
                dict(
                    control=mode,
                    radius=r,
                    coarse=a,
                    fine=b,
                    extrapolated={k: 2 * b[k] - a[k] for k in a},
                )
            )
    return dict(
        scope="Synthetic clock checks on comparison metrics. The radii and source response are controls.",
        steps=[0.002, 0.001],
        drive_step=0.0001,
        raw_example={
            str(v): intervals(0.25, 0.001, "time_only", v).tolist()
            for v in (-0.0001, 0.0001)
        },
        records=results,
    )


if __name__ == "__main__":
    print(json.dumps(report(), indent=2, allow_nan=False))
