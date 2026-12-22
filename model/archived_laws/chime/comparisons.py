"""Test the phase implementation and the link of the spin clocks to native tags."""

import numpy as np

from . import clock, memory, ports, sky


def phase():
    """A controlled port on a single occupied ray implements the phase.

    Compare an eigenray to the zero eigenspace under the same reversible push.
    The setting is the squared comparison result as an operator, prior to
    reading out its noisy pointer. The check uses sharp calibration inputs.
    """
    err = off = 0.0
    movement = []
    for i in range(12):
        zero = ports.IDENTITY - ports.P[i] - ports.Q[i]
        for f in (0.5, 1.0):
            for contrast in (-2.0, -0.5, 0.0, 1.0):
                angle = -memory.H * f * contrast**2 / 2
                pulse = ports.pulse(i, angle)
                err = max(
                    err,
                    np.linalg.norm(
                        pulse @ ports.P[i] - np.exp(1j * angle) * ports.P[i]
                    ),
                )
                off = max(off, np.linalg.norm(pulse @ zero - zero))
                movement.append(np.linalg.norm((pulse - ports.IDENTITY) @ ports.P[i]))
    return dict(
        occupied_residual=float(err),
        muted_residual=float(off),
        maximum_phase_contrast=float(max(movement)),
    )


def tags(log):
    """Native send and return receipts, same ordered pairs as the clock."""
    results = []
    for a, b in clock.PAIRS:
        reports = []
        for src, dest in ((a, b), (b, a)):
            arrival = sky._pulse(log["neighbors"], src, 0)[0][dest]
            back = sky._pulse(log["neighbors"], dest, arrival)[0][src]
            reports.append(back)
        results.append([a, b, *reports])
    return results


def compare(tags, readings):
    """Try one common unit of optical distance per tag hop. Calibrate on pair zero."""
    pairs = np.asarray(tags)
    if (pairs[:, 2] != pairs[:, 3]).any() or list(map(tuple, pairs[:, :2])) != list(
        clock.PAIRS
    ):
        raise ValueError("tag clocks or pair mismatch")
    time = pairs[:, 2] / 2
    d = np.array([item["measured"] for item in readings["likelihood"]])
    se = np.array([item["se"] for item in readings["likelihood"]])
    gain = d[0] / time[0]
    expected = gain * time
    err = (d - expected)[1:]
    sd = np.sqrt(se[1:] ** 2 + (time[1:] / time[0] * se[0]) ** 2)
    return dict(
        first_pair_scale=float(gain),
        held_native_hops=time[1:].tolist(),
        predicted_from_tags=expected[1:].tolist(),
        observed_distance=d[1:].tolist(),
        error_rms=float(np.sqrt(np.mean(err**2))),
        beyond_three_se=int(np.sum(abs(err) > 3 * sd)),
        max_abs_z=float(max(abs(err) / sd)),
    )
