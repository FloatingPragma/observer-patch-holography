"""Conditional work readings from earlier and later meters on the same transfers."""

from collections import Counter
import json
from math import log, sqrt

import numpy as np

from ...unison_loom import balance
from ...unison_reply import front, packet
from ...unison_thread.one_write import scale
from ..echo import release, flux_runs, repeat, paths
from . import acquire, steer


def electric(i, t):
    # Before this write's meter errors, the opening contrast history
    # and actual load transfers determine the two central means.
    mesh, _, u, _, _ = scale.calibrated(i, t)
    words = front._words(i)
    gains = front._gains(mesh, words, t["lab"])
    field = front.field
    e = np.zeros_like(u)
    levels = [np.zeros(len(gains[0]))]
    for gain in gains:
        _, gradient = field.loops_and_gradient(mesh, u)
        e += gain[:, None, None] * field.Y - field.H * gradient
        levels.append(e[:, :3, :3].trace(axis1=1, axis2=2).imag)
        u = u @ field.drift(e)
    return mesh, gains, np.array(levels)


def work_stats(rows):
    # One real midpoint reading per edge, with conditional variance 1/24
    # on a unit transfer. The next choice can depend on previous noise.
    x = np.asarray(rows, dtype=float)
    predicted, read, gradient = x.T

    def advantage(base):
        return float(12 * np.sum((read - base) ** 2 - (read - predicted) ** 2))

    return dict(
        n=len(x),
        predicted=float(predicted.sum()),
        observed=float(read.sum()),
        noise_scale=sqrt(len(x) / 24),
        longitudinal=float(gradient.sum()),
        log_vs_zero=advantage(0),
        log_vs_longitudinal=advantage(gradient),
        log_vs_constant=advantage(1 / 12),
        log_vs_reverse=advantage(-predicted),
    )


def path_report(reader, start):
    rows = []
    fair = Counter()
    totals = []
    for _, (i, t, h) in reader.load():
        mesh, g, levels = electric(i, t)
        w = front._words(i)
        d = balance.design(i)[0]
        green = np.linalg.pinv(d @ d.T, hermitian=True)
        charge = (w[:, :, -1] // 3 % 3) - np.array(i["initial_loads"])
        long = np.vstack((np.zeros(30), charge @ green @ d))
        np.testing.assert_allclose(levels @ d.T, long @ d.T, rtol=0, atol=1e-10)
        m = (t["lo"] + t["hi"]) / 2
        observed = (m + t["close"]) / 12
        forecast = (levels[:-1] + levels[1:]) / 12
        component = (long[:-1] + long[1:]) / 12
        for k, a, b, f in paths.ancestry(i, t["lab"], start)["motions"]:
            (edge,) = np.flatnonzero((d[a] == 1) & (d[b] == -1))
            if g[k - 1, edge] != f:
                raise ValueError("changed sign")
            rows.append([f * x[k - 1, edge] for x in (forecast, observed, component)])
        # All fresh odd comparisons from release to consent including stays.
        # At time of comparison eligibility is decided before the winner.
        mask = mesh.pair[:, 0]
        col = (t["lab"][:, mask] == mesh.pair[:, 1, None]).argmax(-1)
        word = w[np.arange(len(w))[:, None], mask, col]
        delta = word // 9 % 3 - word // 27
        r = g - delta / 2
        np.testing.assert_array_equal(4 * r * r, abs(delta) % 2)
        choices = r[start:][r[start:] != 0]
        fair.update(choices)
        # Keep the measured midpoint total separate from the fair
        # fluctuation price. Even contacts can transfer a whole unit.
        per_edge_work = observed[start:] * g[start:]
        totals.append(float(per_edge_work.sum()))
    n = fair[0.5] + fair[-0.5]
    return dict(
        receipt=packet.digest(reader.BOOK),
        motion=work_stats(rows),
        all_released=dict(
            odd=n,
            plus_half=fair[0.5],
            minus_half=fair[-0.5],
            conditional_surprise=n * log(2),
            innovation_cost=n / 48,
            midpoint_observed=sum(totals),
        ),
    )


def source():
    plus = []
    matched = []
    zero = []
    cycles = {}
    port = None
    for name, (i, t, h) in acquire.load():
        panel, n, j = map(int, name.split("-"))
        if panel == 0:
            continue
        q = 1 - 2 * (n % 2)
        s = j - 1
        w = front._words(i)
        mesh = front.field.layout(i)
        if port is None:
            port = int(mesh.port[3])
        if port != 1 or tuple(mesh.pair[3]) != (3, 4):
            raise ValueError("wrong generator")
        g = front._gains(mesh, w, t["lab"])
        dest = steer.observed(w[2, 4], t["lab"][2, 4], acquire.NEIGHBORS[0])
        if j == 0:
            triple = {}
        m = (t["lo"][2, 3] + t["hi"][2, 3]) / 2
        if dest == 0:
            if g[2, 3] != q:
                raise ValueError("wrong transfer")
            cost = (1 + 2 * q * m) / 12
            triple[j] = cost
            if s == 1:
                mid = q * (m + t["close"][2, 3]) / 12
                expected = q * sum(electric(i, t)[2][2:4, 3]) / 12
                plus.append([q, cost, (1 - 2 * q * steer.ALPHA) / 12, mid, expected])
        if j == 2 and len(triple) == 3:
            matched.append((triple[2] - triple[0]) * q)
            zero.append(triple[1] - (triple[2] + triple[0]) / 2)
        if n in cycles:
            continue
        for k in range(2, len(w)):
            if np.any(g[k]) and np.all(w[k, :, 0] // 27 == w[k, :, -1] // 3 % 3):
                levels = electric(i, t)[2]
                cf = (((t["lo"][k] + t["hi"][k]) / 2 + t["close"][k]) @ g[k]) / 12
                cycles[n] = dict(
                    key=name,
                    write=k + 1,
                    edges=np.flatnonzero(g[k]).tolist(),
                    before=float(levels[k] @ g[k] / 6 + (g[k] @ g[k]) / 12),
                    midpoint=float((levels[k] + levels[k + 1]) @ g[k] / 12),
                    measured=float(cf),
                    sd=float(np.linalg.norm(g[k]) / sqrt(24)),
                )
                break
    out = {}
    for label, index, var in (("source_first", 1, 1 / 12), ("midpoint", 3, 1 / 24)):
        r, p = np.array(plus)[:, index : index + 2].T
        out[label] = dict(
            measured=float(r.sum()),
            predicted=float(p.sum()),
            per_event_min=float(p.min()),
            noise_scale=sqrt(var * len(plus)),
            log_vs_zero=float((r @ r - (r - p) @ (r - p)) / (2 * var)),
        )
    return dict(
        receipt=packet.digest(acquire.BOOK),
        port=port,
        n=len(plus),
        positive_probe=sum(x[0] > 0 for x in plus),
        work=out,
        common=len(matched),
        mean_paired=float(np.mean(matched)),
        max_error=float(max(abs(np.array(matched) + steer.ALPHA / 3))),
        null_error=float(max(abs(np.array(zero)))),
        cycles=list(cycles.values()),
    )


def report():
    return dict(
        immediate=path_report(release, 4),
        held=path_report(flux_runs, 64),
        repeat=path_report(repeat, 4),
        probe=source(),
    )


if __name__ == "__main__":
    print(json.dumps(report(), indent=1, allow_nan=False))
