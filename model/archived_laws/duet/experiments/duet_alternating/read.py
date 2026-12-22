"""Infer a source from a receiver's clock. Predict the next detection without the source sign."""

from base64 import b64decode
from functools import cache
import gzip
from hashlib import sha256
from itertools import product
import json
from math import asin, exp, pi, sin, sqrt
from pathlib import Path

import numpy as np
from scipy.special import rel_entr
from scipy.stats import beta

from model.candidate_laws.duet.experiments.duet_paid import predict
from model.candidate_laws.duet.experiments.duet_transit import walk

BASE = Path(__file__).parent
N = 16384
M = 524288
LIMIT = 4096
TAIL = 1 / (2 * LIMIT + 1)
# Budget .003 each on four calibration rates and twelve counts. Reserve
# .001 for any incorrect classification and .003 for delay-resolved tests.
C = exp((3 + sqrt(5) - 14) / 64) / 16


def fraction(k, n, comparisons):
    if not 0 <= k <= n or n < 1:
        raise ValueError("Invalid clock record")
    a = 0.003 / (2 * comparisons)
    return (
        float(beta.ppf(a, k, n - k + 1)) if k else 0.0,
        float(beta.isf(a, k + 1, n - k)) if k < n else 1.0,
    )


def instrument(rows):
    x = np.array(rows)
    assert x.shape == (2, 32) and 0 <= x.min() and x.max() <= M
    p, q = x.mean(axis=1) / M
    bands = [fraction(int(k), 32 * M, 4) for k in x.sum(axis=1)]
    cut = (p + q) / 2
    if not bands[1][1] < cut < bands[0][0]:
        raise ValueError("Unresolved stationary calibration")

    def error(rate):
        return exp(-M * (rel_entr(cut, rate) + rel_entr(1 - cut, 1 - rate)))

    bound = max(error(bands[0][0]), error(bands[1][1]))
    if bound * 12 * N > 0.001:
        raise ValueError("Clock classification too uncertain for a binary reading")
    return dict(rates=[float(p), float(q)], bands=bands, cut=float(cut), error=bound)


def design(d, s, mode):
    def angle(x):
        return asin(exp((3 + sqrt(5) - x) / 64))

    b = sin((angle(14 - s) - angle(14 + s)) / 2) ** 2 / 256
    spatial = (1 - sqrt(5) / 3) / 2 if mode else 0.0
    x = exp(-d / 64) * sqrt(b + C * C * spatial)
    n = np.arange(1, LIMIT + 1)
    amount = float(np.sum(2 * np.sin(n * asin(x)) ** 2 / (4 * n * n - 1)))
    return dict(phase=2 * asin(x), ideal=pi * x / 4, finite=amount)


def measure(tag, cal):
    paid = int(tag.sum())
    lo, hi = fraction(paid, N, 12)
    # This first inversion uses only the count, not the delays or sign.
    scale = cal["bands"][0]
    p0 = exp((3 + sqrt(5) - 6) / 32)
    return dict(
        charged=paid,
        interval=[lo, hi],
        energy=[4 * lo / pi, 4 * (hi + TAIL) / pi],
        normalized=[
            8 * p0 * lo / (pi * C * scale[1]),
            8 * p0 * (hi + TAIL) / (pi * C * scale[0]),
        ],
    )


@cache
def forecast(d):
    options = []
    for h in range(21):
        posts = tuple(d + int(j == h) for j in range(20))
        options.append(predict.forecast(5, posts, 0))
    p = np.asarray(options)
    assert p.min() >= 0 and np.all(abs(p.sum(axis=1) - 1) < 1e-8)
    return p / p.sum(axis=1, keepdims=True)


def scores(d, home, tag, probe):
    p = forecast(d)
    charge = p[home, probe]
    blank = p[20, probe]
    live = np.where(tag, charge, blank)
    alternatives = {"all": charge, "none": blank, "unknown": p[:20].mean(axis=0)[probe]}
    if min(live) <= 0 or min(float(a.min()) for a in alternatives.values()) <= 0:
        raise ValueError("Detector outside support")
    result = {}
    for label, alt in alternatives.items():
        gain = np.log(live / alt)
        result[label] = [float(gain[use].sum()) for use in (tag, ~tag)]
    return result


@cache
def routes():
    adj = predict.contacts()[0]
    dist = {5: 0}
    queue = [5]
    for h in queue:
        for i in adj[h]:
            if int(i) not in dist:
                queue.append(int(i))
                dist[int(i)] = dist[h] + 1
    assert len(dist) == 20
    return {
        h: min(int(i) for i in adj[h] if dist[i] < dist[h]) for h in range(20) if h != 5
    }


def payments(a, b, answers):
    # The lower address answers first. A 3 ends each transfer. Two funded
    # captures, including equal addresses, cover every requested outgoing hop.
    route = routes()
    paid = pos = 0
    for i, j in zip(a, b, strict=True):
        for h in (int(i), int(j)):
            while h != 5:
                while True:
                    if pos >= len(answers) or answers[pos] > 3:
                        raise ValueError("Invalid payment answer")
                    code = answers[pos]
                    pos += 1
                    if code == 3:
                        break
                h = route[h]
                paid += 1
    if pos != len(answers):
        raise ValueError("Extra payment records")
    return paid, pos - paid


def parse(row):
    d, s, mode, *items = row
    delays, combined, counts, probes = [
        np.frombuffer(b64decode(x, validate=True), dtype=dtype)
        for x, dtype in zip(items[:4], ("<u2", "u1", "<u4", "u1"), strict=True)
    ]
    assert all(x.shape == (N,) for x in (delays, combined, counts, probes))
    assert (
        delays.max() <= LIMIT
        and combined.max() < 40
        and counts.max() <= M
        and probes.max() < 20
    )
    return (
        delays,
        combined % 20,
        counts,
        probes,
        combined >= 20,
        b64decode(items[4], validate=True),
    )


def report():
    raw = gzip.decompress((BASE / "receipts.json.gz").read_bytes())
    samples, rows = json.loads(raw)
    cal = [instrument(x) for x in samples]
    assert len(cal) == 2
    panels = []
    total = waits = 0
    for row, (d, s, mode) in zip(
        rows, product((0, 16), (0, 4, 8), (0, 1)), strict=True
    ):
        assert row[:3] == [d, s, mode]
        delays, home, counts, probe, sign, replies = parse(row)
        settings = cal[d // 16]
        tag = counts < M * settings["cut"]
        reading = measure(tag, settings)
        gain = scores(d, home, tag, probe)
        # Compare with sign and design only after forecasting.
        assert not np.any(sign[delays == 0])
        n, w = payments(home, probe, replies)
        total += n
        waits += w
        panels.append(
            dict(
                background=d,
                split=s,
                mode=mode,
                reading=reading,
                design=design(d, s, mode),
                gain=gain,
                paid=n,
                waits=w,
                timeouts=int(sum(map(int, delays == 0))),
                errors=int((sign != tag).sum()),
            )
        )
    keys = ("all", "none", "unknown")
    gains = {k: np.sum([r["gain"][k] for r in panels], axis=0).tolist() for k in keys}
    return dict(
        sha256=sha256(raw).hexdigest(),
        calibration=cal,
        panels=panels,
        payments=total,
        waits=waits,
        gain=gains,
    )


def save():
    if not __debug__:
        raise RuntimeError("Enable accounting checks")
    result = report()
    walk.save_result(BASE / "results.json", result)
    print(result["calibration"])
    for row in result["panels"]:
        r = row["reading"]
        print(
            row["background"],
            row["split"],
            row["mode"],
            r["charged"],
            row["errors"],
            row["timeouts"],
            round(N * row["design"]["finite"], 3),
            np.round(r["normalized"], 5),
        )
    print(result["gain"], result["payments"], result["waits"])


if __name__ == "__main__":
    save()
