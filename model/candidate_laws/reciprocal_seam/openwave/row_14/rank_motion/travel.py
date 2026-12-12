"""The two actual vacancies at either end are alternative positions of a single hole."""

from math import acos, asin, cos, sin, sqrt
import numpy as np
from scipy.linalg import eigh

from .apparatus import D, finite
from .certify import solve, difference, scaled


STEP = 2**32


def profile(p, orders, probs):
    """About the fifth occupied rank, with the gap left in the site ruler."""
    mask = (1 - 2 * p) * (np.eye(3) - 1 / 3) + p / 3
    per_rank = np.repeat(mask / 3, 3, axis=1)
    groups = probs.sum(axis=0) @ mask
    shells = np.zeros(
        1 + max(max(r) - r[4] for r in orders) + max(r[4] - min(r) for r in orders)
    )
    for row, pr in zip(orders, probs):
        charge = pr @ per_rank
        for j, x in enumerate(row):
            shells[abs(x - row[4])] += charge[j]
    assert abs(shells.sum() - p) < 1e-10
    used = max(max(max(r) - r[4], r[4] - min(r)) for r in orders)
    return dict(
        groups=groups.tolist(),
        shells=shells[: used + 1].tolist(),
        signed_moment=float(shells @ np.arange(len(shells)) ** 2),
    )


def folded(p, a2):
    h = finite(p, a2, -3 * p)
    assert np.array_equal(h, h[::-1, ::-1])
    reports = []
    for sign in (1, -1):
        half = h[:15, :15] + sign * h[:15, 15:][:, ::-1]
        v, eng, rep = solve(half, np.zeros_like(half), D)
        z = v.real
        if z[1] < 0:
            z = -z
        normalized = np.r_[z, sign * z[::-1]] / sqrt(2)
        assert np.linalg.norm(h @ normalized / D - float(eng[1]) * normalized) < 1e-10
        reports.append((normalized, eng, rep))
    plus, minus = reports
    return h, plus, minus


def all_modes(initial, modes, angle):
    """Bound the same terminal readout with arbitrary higher-line phases."""
    receiver = initial[::-1]
    recv = modes @ receiver
    launches = {
        "compact": initial,
        "cyclic": np.r_[np.exp(2j * np.pi * np.arange(3) / 3) / sqrt(3), np.zeros(27)],
    }
    out = {}
    for name, u in launches.items():
        z = modes @ u
        low = abs(recv @ (z * np.array([1, np.exp(-2j * angle)])))
        tail = sqrt((1 - np.linalg.norm(recv) ** 2) * (1 - np.linalg.norm(z) ** 2))
        # Deliberate display pad for numerical vector and phase rounding.
        assert low > tail + 1e-7
        out[name] = dict(
            low_projection=float(np.linalg.norm(z) ** 2),
            retained_amplitude=float(low),
            maximum_extra_amplitude=tail,
            opposite_probability=[
                float((low - tail - 1e-7) ** 2),
                min(1.0, float((low + tail + 1e-7) ** 2)),
            ],
        )
    return out


def two_arms(p, a2):
    h, plus, minus = folded(p, a2)
    gap = difference(minus[1], plus[1])
    assert gap[0] > 0 and STEP * gap[1] < 3
    angle = STEP * float((gap[0] + gap[1]) / 2)
    # End filter uses exactly the old fully occupied contact matrix
    # at the held exterior pressure. The reflected wave has the same shape.
    _, v = eigh(h[:3, :3] / D)
    initial = np.r_[v[:, 0], np.zeros(27)]
    g = np.array([plus[0], minus[0]])
    selected = (g @ initial) ** 2
    acquired = []
    orders = [[j for j in range(10) if j != r] for r in range(10)]
    for step in range(4):
        amp = ((g[0] + np.exp(-1j * angle * step) * g[1]) / sqrt(2)).reshape(10, 3)
        q = abs(amp) ** 2
        positions = q.sum(axis=1)
        end = np.array([abs(amp[0] @ v[:, 0]) ** 2, abs(amp[-1] @ v[::-1, 0]) ** 2])
        acquired.append(
            dict(
                step=step,
                hole=positions.tolist(),
                compact_same_filter=end.tolist(),
                rank_means=(positions @ np.array(orders)).tolist(),
                profile=profile(p, orders, q),
            )
        )
    # Use the central two outcomes to read the whole reflection doublet.
    # The probability of a hole on the left half reads cos(gap*t).
    diff = [2 * sum(d["hole"][:5]) - 1 for d in acquired]
    count = round(sin(0.5) ** 2 * 10**15)
    unit = 2 * asin(sqrt(count / 10**15))
    measured = acos(diff[1] / diff[0]) / (unit * STEP)
    assert (
        max(
            abs(a - diff[0] * cos(measured * unit * STEP * k))
            for k, a in enumerate(diff)
        )
        < 1e-11
    )
    assert abs(measured * STEP - angle) < 1e-11
    # A complete interchange is half a beat later, even for the tails.
    assert np.allclose((g[0] + g[1])[::-1], g[0] - g[1])
    assert (
        np.min(np.array(acquired[0]["rank_means"]) - acquired[2]["rank_means"]) > 0.75
    )
    controls = []
    if p:
        for b2 in (-2, -4):
            biased = finite(p, a2, b2)
            _, vv = eigh(biased[:3, :3] / D)
            trial = np.r_[vv[:, 0], np.zeros(27)]
            e, r = eigh(biased / D)
            # Numerical upper estimate on reaching the opposite compact
            # end with any phases of the thirty lines.
            upper = float(
                np.sum(abs(r.T @ trial) * np.linalg.norm(r[-3:], axis=0)) ** 2
            )
            controls.append(
                dict(
                    b2=b2,
                    tilt=float((biased[0, 0] - biased[-3, -3]) / D),
                    opposite_ceiling=upper,
                    old_compact_overlap=float((v[:, 0] @ vv[:, 0]) ** 2),
                )
            )
    return dict(
        even=plus[2],
        odd=minus[2],
        gap_x1e24=scaled(gap, 24),
        release_overlap=selected.tolist(),
        no_doublet_filter=all_modes(initial, g, angle),
        exposures=acquired,
        clock_bright_x1e15=count,
        measured_gap=measured,
        half_beat_action=np.pi / measured,
        integer_controls=controls,
    ), gap
