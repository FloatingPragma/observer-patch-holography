"""What survives a path deformation at fixed endpoints? Only delivered reports enter."""

import json
from math import log, sqrt
import numpy as np
from scipy.sparse.csgraph import shortest_path
from scipy.stats import binom

from ...unison_loom import balance
from ...unison_reply import front, packet
from ..exchange import depth, remote_score as instrument
from . import runs


def prediction(c, f, linear=False):
    # Central response during the no-current portion of this preparation.
    e = f.astype(float)
    angle = e / 3
    rows = [e.copy()]
    for _ in range(24):
        v = angle @ c
        g = 0.4 * v if linear else depth.force(v)
        e -= c @ g
        angle += e / 3
        rows.append(e.copy())
    return np.array(rows)


def path(path, pairs):
    x = np.zeros(30)
    for a, b in zip(path[:-1], path[1:], strict=True):
        e = pairs.index((min(a, b), max(a, b)))
        x[e] = 1 if a < b else -1
    return x


def routes(x, templates):
    # Two equally likely signs for each of two routes.
    ll = []
    for y in templates:
        z = np.sum(x * y) / 3
        ll.append(float(np.logaddexp(z, -z) - log(2) - np.sum(y * y) / 6))
    return ll


def fraction_outside(data, initial):
    num = np.sum(data[:, abs(initial) < 1e-8] ** 2, axis=1)
    den = np.sum(data**2, axis=1)
    if den.min() < 1e-12:
        raise ValueError("unresolved support")
    return num / den


def report():
    calibration = {}
    noisy = []
    blind = []
    total = 0
    count = 0
    for name, (i, t, h) in runs.load():
        total += len(h)
        count += 1
        if not calibration:
            d = balance.design(i)[0]
            c = balance.loops(i, d)
            projection = d.T @ np.linalg.pinv(d @ d.T, hermitian=True) @ d
            distances = shortest_path((d @ d.T) < 0)
            pairs = list(map(tuple, front.field.layout(i).pair.tolist()))
            lines = [path(p, pairs) for p in runs.PATHS]
            means = [prediction(c, x) for x in lines]
            if set(i["faces"][14]) & (set(i["faces"][1]) | set(i["faces"][2])):
                raise ValueError("shared endpoint corner")
        if name.startswith("cal"):
            calibration[name] = t
        elif int(name) <= 96:
            blind.append(instrument.local(t, i["faces"][14]))
        else:
            noisy.append(t["close"][:25])

    def arm(k, s):
        return calibration[f"cal-{k}-{1 + s}"]

    template = [
        (
            instrument.local(arm(k, 1), [3, 8, 9])
            - instrument.local(arm(k, -1), [3, 8, 9])
        )
        / 2
        for k in (0, 6)
    ]
    decisions = np.array([routes(x, template) for x in blind])
    truth = []
    gains = []
    # Only after reading blind decisions, check source labels and every actual transfer.
    for (name, n, k, s), (key, (i, t, h)) in zip(
        runs.cases(), runs.load(), strict=True
    ):
        if name != key or len(h) < 26 or i["stop_flags"][-1] != 0:
            raise ValueError("settlement")
        f = front._gains(front.field.layout(i), front._words(i), t["lab"])
        np.testing.assert_array_equal(f[0], s * lines[k])
        np.testing.assert_array_equal(f[1:25], 0)
        np.testing.assert_allclose(
            abs(t["lo"][0] - t["hi"][0]), 2 * np.pi * sqrt(12), atol=1e-12, rtol=0
        )
        if 1 <= n <= 96:
            truth.append(int(k == 6))
        elif n >= 97:
            x = s * noisy[n - 97]
            gains.append(
                [
                    (np.sum((x - b) ** 2) - np.sum((x - means[k]) ** 2)) / 6
                    for b in (
                        lines[k],
                        projection @ lines[k],
                        prediction(c, lines[k], True),
                    )
                ]
            )
    paired = [
        (arm(j, 1)["close"][:25] - arm(j, -1)["close"][:25]) / 2 for j in range(7)
    ]
    table = []
    for p, y, f, mu in zip(runs.PATHS, paired, lines, means, strict=True):
        static = y @ projection
        error = float(np.max(abs(y - mu)))
        static_gap = float(np.max(abs(static - projection @ f)))
        if max(error, static_gap) > 1e-8:
            raise ValueError("meter check")
        off = fraction_outside(y, y[0])
        table.append(
            dict(
                path=p,
                edges=len(p) - 1,
                distance=int(distances[p[0], p[-1]]),
                initial=float(y[0] @ y[0] / 12),
                longitudinal=float(np.mean(np.sum(static**2, axis=1)) / 12),
                off_at_2=float(off[1]),
                max_off=float(max(off)),
                mean_off_after_first=float(off[1:].mean()),
                largest_shift_error=error,
                static_gap=static_gap,
            )
        )
    costs = np.array([x["longitudinal"] for x in table[:5]])
    trend = costs[0] + np.arange(5) * (costs[1] - costs[0])
    diff = paired[6] - paired[0]
    overlap = c.T @ diff[0]
    corner = int(abs(overlap).argmax())
    np.testing.assert_allclose(
        diff[0], c[:, corner] * np.sign(overlap[corner]), atol=1e-12
    )
    np.testing.assert_allclose(diff @ d.T, 0, atol=1e-10)
    off = fraction_outside(diff, diff[0])
    decisions = decisions[:, 1] - decisions[:, 0]
    hits = int(sum((decisions > 0) == np.array(truth)))
    return dict(
        receipt=packet.digest(runs.BOOK),
        runs=count,
        writes=total,
        seals=20 * count,
        paths=table,
        linear_prediction=trend.tolist(),
        slope_residual=(costs - trend).tolist(),
        closed_difference=dict(
            corner=corner,
            off_at_2=float(off[1]),
            max_off=float(max(off)),
            write_of_max=int(off.argmax() + 1),
            diagonal_gap=float(abs(diff @ d.T).max()),
        ),
        log_vs=dict(
            zip(
                ("frozen", "longitudinal", "linear"),
                np.sum(gains, 0).tolist(),
                strict=True,
            )
        ),
        blind=dict(
            n=len(truth),
            correct=hits,
            tail=float(binom.sf(hits - 1, len(truth), 0.5)),
            hidden_detours=sum(truth),
            log_vs_wrong=float((2 * np.array(truth) - 1) @ decisions),
            by_route=[
                [
                    int(sum((np.array(truth) == j) & ((decisions > 0) == k)))
                    for k in (0, 1)
                ]
                for j in (0, 1)
            ],
            trials=list(zip(truth, decisions.tolist(), strict=True)),
        ),
    )


if __name__ == "__main__":
    print(json.dumps(report(), indent=1, allow_nan=False))
