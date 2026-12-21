"""Cross-predict all clock outcomes over the full nonnegative idle-angle range."""

from functools import lru_cache
import gzip
from hashlib import sha256
import json
from math import asin, exp, log, pi, sqrt
from pathlib import Path

import numpy as np

from . import decode, walk

BASE = Path(__file__).parent
H = exp((3 + sqrt(5) - 14) / 32) / 256
TIMES = (256, 1536)
GUARD = 1e-3
DEPTH = 22


@lru_cache(maxsize=4)
def modes(graph):
    adj = np.asarray(graph)
    p = np.zeros((20, 20))
    p[np.arange(20)[:, None], adj] = 1 / 3
    assert np.array_equal(p, p.T)
    lam, u = np.linalg.eigh(p)
    lam[-1] = 1.0
    return lam, u[5] * u, adj


def profiles(graph, t, angles):
    """One probability for each possible receiving home at the survey."""
    lam, basis, adj = modes(graph)
    x = np.asarray(angles).reshape(-1, 1)
    a2 = (1 - H) * np.cos(x) ** 2
    b2 = (1 - H) * np.sin(x) ** 2
    # cos(omega)=(1-h)cos(2x)+h*lambda. Avoid cancellation near either end.
    small = 2 * b2 + H * (1 - lam)
    large = 2 * a2 + H * (1 + lam)
    omega = 2 * np.arctan2(np.sqrt(small), np.sqrt(large))

    def wave(n):
        return (n * np.sinc(n * omega / pi) / np.sinc(omega / pi)) @ basis.T

    now, last = wave(t), wave(t - 1)
    contact = now[:, adj] - last[:, :, None]
    mass = (
        H / 3 * np.sum(contact**2, axis=2)
        + a2 * (now - last) ** 2
        + b2 * (now + last) ** 2
    )
    if np.max(abs(mass.sum(axis=1) - 1)) > 2e-8:
        raise ValueError("Unnormalized survey profile")
    return mass / mass.sum(axis=1, keepdims=True)


def marks():
    """Only clock bits, in instrument order. No outcome file."""
    raw = gzip.decompress((BASE / "marks.bin.gz").read_bytes())
    pos = 0
    data = []
    for _ in range(3):
        panel = []
        for _ in TIMES:
            blocks = []
            for m in (24, 192):
                size = 2048 * 2 * 20 * m // 8
                pairs = np.unpackbits(
                    np.frombuffer(raw, dtype="u1", count=size, offset=pos)
                )
                counts = pairs.reshape(2, 1024, 2, 20, m)[:, :, 1].sum(
                    axis=-1, dtype=np.int64
                )
                blocks.append(np.exp(decode.factors(counts, m)))
                pos += size
            panel.append(np.ascontiguousarray(np.concatenate(blocks, axis=1)))
        data.append(panel)
    assert pos == len(raw)
    return sha256(raw).hexdigest(), data


def scores(graph, panel, x, radius=None):
    """Half log likelihoods up to common constants, or upper bounds on a box."""
    result = np.zeros((len(x), 2))
    for t, weights in zip(TIMES, panel, strict=True):
        q = profiles(graph, t, x)
        if radius is not None:
            left = profiles(graph, t, x - radius) - q
            right = profiles(graph, t, x + radius) - q
        for half, rows in enumerate(weights):
            z = q @ rows.T
            score = np.log(z).sum(axis=1)
            if radius is not None:
                gradient = (1 / z) @ rows
                span = np.ptp(gradient, axis=1)
                linear = np.maximum(
                    (left * gradient).sum(axis=1), (right * gradient).sum(axis=1)
                )
                curvature = span * ((2 * t + 1) * radius) ** 2
                first = span * min(1.0, (2 * t + 1) * radius)
                score += np.minimum(first, linear + curvature)
            result[:, half] += score
    return result


def estimate(graph, panel):
    width = pi / 2**15
    grid = np.arange(2**14 + 1) * width
    likelihood = np.vstack(
        [scores(graph, panel, grid[j : j + 128]) for j in range(0, len(grid), 128)]
    )
    points = grid[likelihood.argmax(axis=0)]
    for _ in range(10):
        width /= 2
        for half in (0, 1):
            xs = np.clip(points[half] + np.arange(-1, 2) * width, 0, pi / 2)
            points[half] = xs[scores(graph, panel, xs)[:, half].argmax()]
    return points


def regions(graph, panel, depth=DEPTH):
    """Cross-fit rather than maximizing over the test half. Retain every possible alias."""
    points = estimate(graph, panel)
    predicted = np.diag(scores(graph, panel, points[::-1]))
    active = np.arange(2**11)
    sizes = []
    for level in range(11, depth + 1):
        radius = pi / 2 ** (level + 2)
        retained = []
        for j in range(0, len(active), 128):
            ids = active[j : j + 128]
            upper = scores(graph, panel, (2 * ids + 1) * radius, radius)
            ratios = predicted - upper
            low = np.logaddexp(ratios[:, 0], ratios[:, 1]) - log(2)
            retained.extend(ids[low <= log(300) + GUARD])
        sizes.append(len(retained))
        if not retained or level == depth:
            break
        active = np.ravel([[2 * j, 2 * j + 1] for j in retained])
    runs = []
    for j in retained:
        if runs and runs[-1][1] == j:
            runs[-1][1] = int(j) + 1
        else:
            runs.append([int(j), int(j) + 1])

    def ratio(angles):
        return (2 * sqrt((1 - H) / H) * np.sin(angles)).tolist()

    return dict(
        estimates=ratio(points),
        grid_runs=runs,
        depth=level,
        bands=ratio(np.asarray(runs) * pi / 2 ** (level + 1)),
        counts=sizes,
    )


def payment():
    """Stationary native comparisons on a different detector, before any flight."""
    walks = json.loads(gzip.decompress((BASE / "walks.json.gz").read_bytes()))
    offers = [len(row[4]) == 1 for trip in walks for row in trip]
    first = sum(offers)
    attenuation = exp(-1 / 64)

    def rates(x):
        return sqrt(x / attenuation), sqrt(x * attenuation)

    p, q = rates(first / len(offers))
    interval = decode.interval(first, len(offers), 1)
    return dict(
        first=first,
        requests=len(offers),
        probability=list(interval),
        rates=[p, q],
        bounds=[list(rates(x)) for x in interval],
        coherence=[decode.coherence(m, p, q) for m in (24, 192)],
    )


def payment_echo(graph, calibration):
    """Forecast each echo from the visits and earlier payments, without survey answers."""
    for split in (0, 4, 8):
        for t in TIMES:
            q = decode.arm(graph, split, t)[0]
            for m, g in zip((24, 192), calibration["coherence"], strict=True):
                yield split, t, m, float(g + (1 - g) * (q @ q))


def report():
    digest, groups = marks()
    graph = tuple(map(tuple, walk.report()["neighbours"]))
    sets = []
    for group in groups:
        result = regions(graph, group)
        print(
            result["estimates"],
            len(result["bands"]),
            result["bands"][:10],
            result["counts"],
            flush=True,
        )
        sets.append(result)
    return dict(sha256=digest, sets=sets, earlier=payment())


def save():
    if not __debug__:
        raise RuntimeError("Enable custody checks")
    result = report()
    walk.save_result(BASE / "bands.json", result)
    print(result["earlier"])


if __name__ == "__main__":
    save()
