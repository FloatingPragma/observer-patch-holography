"""Clock comparisons from independent detector thresholds. No fitted link phase."""

from itertools import product
import json
from flint import arb, ctx
import numpy as np
from ...unison_reply import packet, front
from ..belt import runs as belt
from . import detour_runs as near, far_runs as far, phase_math, ratio


def merge(intervals):
    out = []
    for a, b in sorted(intervals):
        if b < a:
            continue
        if out and a <= out[-1][1]:
            out[-1][1] = max(out[-1][1], b)
        else:
            out.append([a, b])
    return out


def intersect(x, y):
    return merge((max(a, c), min(b, d)) for (a, b), (c, d) in product(x, y))


def cosine(plus, minus, pad=1.0e-9):
    def bracket(x):
        low, h = x
        if low < 0 or h > 1 or abs(h - low) != 2**-12:
            raise ValueError("threshold depth")
        return arb((low + h) / 2, (h - low) / 2 + pad)

    a, b = ratio.bounds(5 * (bracket(plus) + bracket(minus)) - 4)
    if b < -1 or a > 1:
        raise ValueError("invalid visibility")
    return [max(a, -1.0), min(b, 1.0)]


def angles(c):
    # Evaluate endpoints separately. Returning enclosing dyadic floats
    # avoids taking acos of a rounded ball straddling +/-1.
    def angle(y):
        return arb(y).acos() * 6 / arb.pi()

    return [ratio.bounds(angle(c[1]))[0], ratio.bounds(angle(c[0]))[1]]


def lost(stay, travel, limit):
    x, y = angles(stay), angles(travel)

    def signs(pair):
        a, b = pair
        return ((a, b), (-b, -a))

    # In periods, the two signed principal phases lie in [-6,6].
    candidates = [
        [a - d + 12 * n, b - c + 12 * n]
        for (a, b), (c, d), n in product(signs(x), signs(y), (-1, 0, 1))
    ]
    return intersect(candidates, [[-limit, limit]])


def envelope(panels, window):
    valid = [[-window, window]]
    separate = {}
    for T, cosines in panels.items():
        allowed = lost(*cosines, window)
        separate[str(T)] = allowed
        valid = intersect(valid, allowed)
    if not valid:
        raise ValueError("inconsistent phases")
    # Interpret only under matched windows and a proper-time clock.
    epsilon = valid[-1][-1]
    if not 0 <= epsilon <= window:
        raise ValueError("no admissible deficit")
    remaining = window - epsilon
    maximum = ratio.bounds((arb(epsilon) * (2 * window - epsilon)).sqrt() / 2)[1]
    lower = {}
    if window == 6:
        # Conservative floors from the separate angular calibration.
        for D in (0.64, 0.809):
            longest = (arb(window) ** 2 - 4 * arb(D) ** 2).sqrt()
            lower[str(D)] = dict(
                minimum_loss=ratio.bounds(window - longest)[0],
                lapse_needed=ratio.bounds(arb(remaining) / longest)[0],
            )
    return dict(
        cosine={str(k): v for k, v in panels.items()},
        separate=separate,
        allowed=valid,
        epsilon=epsilon,
        dmax=maximum,
        conditional=lower,
    )


def check_paths(module):
    counts = 0
    duration = 0
    selected = {}
    phases = {}
    weight = {}
    for case, (key, (i, t, h)) in zip(module.cases(), module.load(), strict=True):
        if module == near:
            name, route, q, _, j, k = case
            T = 9
        else:
            name, T, route, q, j, k = case
        if name != key:
            raise ValueError("case")
        path = phase_math.ledger(i, t, belt.SIDE)
        if (
            path["D"]["M"] != T - 1 - (route if module == far else 0)
            or path["V"]["M"] != 1 - T
        ):
            raise ValueError("integrated weight")
        if (path["D"]["detector"], path["V"]["detector"]) != (5, 15):
            raise ValueError("wrong paths")
        # Changing the prepared phase or bisection uniform may only change
        # the signs measured at the meeting.
        label = (T, route, q)
        control = phases.setdefault(label, (i, t, h))
        if i != control[0]:
            raise ValueError("changed contacts")
        for z in t:
            np.testing.assert_array_equal(t[z], control[1][z])
        np.testing.assert_array_equal(h[:-1], control[2][:-1])
        if j == 0 and k == 1:
            selected[label] = (i, t)
            weight[label] = path["D"]["M"]
        counts += 1
        duration += T
    results = []
    for T, r, q in sorted(selected):
        if r:
            continue
        (i, t), (b, u) = selected[T, 0, q], selected[T, 1, q]
        end = 3 if module == near else 7
        w, x = front._words(i), front._words(b)
        np.testing.assert_array_equal(w[0], x[0])
        np.testing.assert_array_equal(
            w[end - 1, :, -1] // 3 % 3, x[end - 1, :, -1] // 3 % 3
        )
        for channel in t:
            np.testing.assert_array_equal(t[channel][0], u[channel][0])
        delta = t["rate"] - u["rate"]
        peak = abs(delta).max(axis=(1, 2))
        first = int(np.flatnonzero(peak > 1.0e-9)[0]) + 1
        if first != 3 or peak[end:].max() < 0.01:
            raise ValueError("missing persistent loop response")
        results.append(
            dict(
                T=T,
                q=q,
                first=first,
                first_peak=float(peak[first - 1]),
                peak_after_return=float(peak[end:].max()),
                M=[weight[T, k, q] for k in (0, 1)],
            )
        )
    return dict(
        receipt=packet.digest(module.BOOK),
        settled=counts,
        writes=duration,
        seals=20 * counts,
        loops=results,
    )


def report():
    a, b = near.brackets(), far.brackets()
    short = check_paths(near)
    long = check_paths(far)
    with ctx.workprec(128):
        short["readings"] = {
            str(h): {
                str(q): envelope(
                    {9: [cosine(a[r, q, h, 0], a[r, q, h, 2]) for r in (0, 1)]}, 2
                )
                for q in belt.POL
            }
            for h in (11, 1)
        }
        long["readings"] = {
            str(q): envelope(
                {
                    T: [cosine(b[T, r, q, 0], b[T, r, q, 2]) for r in (0, 1)]
                    for T in (10, 12)
                },
                6,
            )
            for q in belt.POL
        }
    return dict(short=short, long=long)


if __name__ == "__main__":
    print(json.dumps(report(), indent=1, allow_nan=False))
