"""How much curvature can the same screen order and all screen clocks miss?"""

from math import comb, cos, exp, log, pi, sin, sqrt, acos
from pathlib import Path
import json

import numpy as np

from ...unison_reply import packet
from .. import acquire, chart

OUTPUT = Path(__file__).with_suffix(".json")
GAMMA = pi / (6 * log(3))
STEP = 0.76
SCALE = GAMMA / STEP


def geometry(alpha, a=SCALE):
    """Static metric comparison. Orthonormal components in units of 1/a²."""
    # At the equator the spatial warp W=a*N*cos(u) and the lapse N
    # are stationary in proper normal distance l. dl=a*N*du.
    lapse_second = -2 * alpha / a**2
    warp_second = -(1 + 2 * alpha) / a
    e00 = 1 / a**2 - 2 * warp_second / a
    screen = lapse_second + warp_second / a
    normal = -1 / a**2
    dG = 4 * alpha / a**2
    return dict(
        alpha=alpha,
        screen_period=a * STEP,
        einstein_a2=[v * a**2 for v in (e00, screen, screen, normal)],
        fixed_volume_area_leading=-4 * pi * dG / 15,
        fixed_radius_volume_leading=-4 * pi * dG / 45,
        off_screen_frequency_at_one_period=exp(-alpha * sin(GAMMA / (2 * a)) ** 2),
    )


def angles(info):
    adj = chart.parents(info)
    basis = chart.frame(adj)
    sites = np.column_stack((basis, np.zeros(len(basis))))
    return adj, np.arccos(np.clip(sites @ sites.T, -1, 1))


def optical(alpha, u):
    """Optical lengths per unit normal angle and per unit angular arc."""
    N = exp(-alpha * sin(u) ** 2)
    return np.array([SCALE * N, SCALE * N * cos(u)]) / N


def counts(info, tape, h):
    """Read the directed import order from successive delivered visits."""
    adj, angle = angles(info)
    n = len(adj)
    reach = np.zeros((len(h) * n, len(h) * n), bool)
    names = np.arange(n)
    for j, lab in enumerate(tape["lab"]):
        actual = np.zeros_like(adj)
        actual[names[:, None], lab] = 1
        np.testing.assert_array_equal(actual, adj)
        if j:
            before = (j - 1) * n
            parents = before + np.column_stack((names, lab))
            for k, pp in enumerate(parents):
                dest = j * n + k
                reach[dest] = reach[pp].any(axis=0)
                reach[dest, pp] = True
    version = np.repeat(np.arange(len(h)), n)
    dt = GAMMA * (version[:, None] - version[None, :])
    cost = SCALE * np.tile(angle, (len(h), len(h)))
    # Adjacent versions of a given home have their full clock time.
    predicted = (dt > 0) & (dt >= cost)
    np.testing.assert_array_equal(predicted, reach)
    np.testing.assert_array_equal(predicted.T, chart.dependency(adj, len(h)))
    return dict(
        writes=len(h), comparisons=comb(len(h) * n, 2), ordered=int(reach.sum())
    )


def clock_bound(i, t, h):
    """The same four-write record by itself suffices. Allow arbitrary offsets."""
    if len(h) != 4:
        raise ValueError("need two pairs of endpoints separated by three writes")
    adj, angle = angles(i)
    if t["lab"][0, 8, 1] != 18 or t["lab"][0, 18, 0] != 8:
        raise ValueError("missing meeting")
    gaps = chart.lags(adj)
    if gaps[8, 5] != 4 or gaps[5, 8] != 4 or gaps[8, 18] != 1:
        raise ValueError("different order")
    for x, y in ((8, 5), (5, 8)):
        cone = {x}
        for j in range(1, 4):
            cone |= {int(p) for site in cone for p in t["lab"][j, site]}
        if y in cone:
            raise ValueError("expected incomparable endpoints")
    theta = acos(sqrt(5) / 3)
    np.testing.assert_allclose(
        [angle[8, 5], angle[8, 18]], [pi - theta, theta], atol=1e-12, rtol=0
    )
    upper = (pi - theta) / 3
    A = theta / upper
    c = cos(upper / 2)
    clock = json.loads((OUTPUT.parent / "read.json").read_bytes())
    if clock["receipt"] != packet.digest(OUTPUT.parent / "crossing.json.gz"):
        raise ValueError("clock record")
    low = min(v[0] for v in clock["durations"].values())
    return dict(
        opening=202612743,
        nonreach=[[8, 5], [5, 8]],
        travel=[[8, 18], [18, 8]],
        theta=theta,
        angular_step_upper=upper,
        base_distance_lower=A,
        inverse_scale_lower=c,
        conditional_duration_upper=sqrt(1 - A * A) / c,
        sharp_duration_upper=sqrt(1 - A * A),
        nominal_duration_upper=sqrt(1 - (theta / STEP) ** 2),
        shorter_leg_measured_lower=low,
        required_peak_scale=low / sqrt(1 - A * A),
        clock=packet.digest(OUTPUT.parent / "read.json"),
    )


def report():
    rows = []
    bound = None
    for arm, _, (i, t, h) in acquire.load("fit"):
        if arm[-1] is None:
            if arm[3] == 202612743:
                bound = clock_bound(i, t, h)
            rows.append(dict(opening=arm[3], **counts(i, t, h)))
    return dict(
        receipt=packet.digest(acquire.paths("fit")[0]),
        scope="previous-version imports only",
        gamma=GAMMA,
        scale=SCALE,
        step=STEP,
        ordinary=len(rows),
        histories=rows,
        clock_bound=bound,
        total={
            k: sum(v[k] for v in rows) for k in ("writes", "comparisons", "ordered")
        },
        conditional_examples=[geometry(v) for v in (-0.125, 0, 0.125)],
    )


if __name__ == "__main__":
    data = report()
    OUTPUT.write_text(json.dumps(data, indent=2, allow_nan=False) + "\n")
    print(data["total"], data["conditional_examples"])
