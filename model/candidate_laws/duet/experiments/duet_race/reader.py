"""Infer a directional preference from two role-specific clock rates."""

import gzip
from hashlib import sha256
import json
from math import log, sqrt
from pathlib import Path

import numpy as np
from scipy.optimize import brentq

from ..duet_split import read
from .balance import panel
from .release import PAIR, SERVICES, TAPES, launch

REPORT = Path(__file__).with_name("response.json")


def books():
    raw = gzip.decompress(TAPES.read_bytes())
    return sha256(raw).hexdigest(), json.loads(raw)


def profile():
    """Backwards walk count on the delivered graph, for one writing on 0--1."""
    mesh, _, depth = launch.apparatus()
    a = np.zeros((20, 20))
    for x, y in mesh[0].pair:
        a[x, y] = a[y, x] = 1
    return sum(np.linalg.matrix_power(a, k)[:, :2].sum(1) / 4 ** (k + 1) for k in range(depth))


def fit(table, expected):
    """Likelihood for an upper hand. Retain every retry at its observed price."""
    q = np.arange(6, 10)
    r = np.exp((3 + sqrt(5) - q) / 32)
    miss, hit = table.T

    def score(a):
        return float(hit.sum() * log(a) + miss @ np.log1p(-a * r))

    def derivative(a):
        return hit.sum() / a - miss @ (r / (1 - a * r))

    best = 1.0 if derivative(1) >= 0 else float(brentq(derivative, 1e-10, 1))

    def margin(a):
        return score(a) - score(expected) + log(200)

    limits = [
        float(brentq(margin, 1e-10, best)),
        1.0 if margin(1) >= 0 else float(brentq(margin, best, 1)),
    ]
    return dict(
        by_price=table.tolist(),
        factor=best,
        interval=limits,
        expected=expected,
        gain_over_blank=score(expected) - score(1),
    )


def toward(a, b):
    """Probability that 6 is the chosen payer, including a possible empty answer."""
    return float(b / (a + b))


def marks_only(tapes):
    """Keep local ready marks and roles. No price, score or remote answer."""
    counts = np.zeros((2, 2), int)
    for tape in tapes:
        for donor, mask, *_ in tape:
            for h in range(2):
                counts[h, int(donor == h)] += (mask >> h) & 1
    ratio = counts[:, 1] / counts[:, 0]
    return dict(by_role=counts.tolist(), factors=ratio.tolist(), toward=toward(*ratio))


def evaluate():
    pin, suffix = books()
    initial, prefix = read.archive(launch.OTHER)
    # First group has sharp upper hands at both sites. Other groups
    # are the reserved comparisons, including every other terminal tag.
    contacts = list(map(tuple, launch.apparatus()[0][0].pair.tolist()))
    clocks = np.zeros((2, 2, 4, 2), int)
    directions = np.zeros((3, 2), int)
    funded = np.zeros_like(directions)
    empty = np.zeros_like(directions)
    held_work = np.zeros((3, 2), int)
    for i, (pre, post) in enumerate(zip(prefix, suffix, strict=True)):
        assert pre[-1][4] == "strict"
        tag = pre[-1][-1][-2]
        n, _, _, _, _ = read.observe(pre, contacts, launch.OTHER_ROUTE)
        charges = [7, 6 + n]
        group = 1 if (i // 2) % 2 == 0 else 0 if tag == 4 else 2
        served = 0
        if group:
            held_work[n, 0] += 1
        for bit, mask, q, r, x, y in post:
            assert bit in (0, 1) and mask in range(4) and charges == [q, r]
            if group == 0:
                for h in range(2):
                    clocks[h, int(h == bit), charges[h] - 6, (mask >> h) & 1] += 1
            if mask == 3:
                served += 1
                if group:
                    held_work[n, 1] += x - 6
                directions[group, bit] += 1
                if min(charges) > 6:
                    funded[group, bit] += 1
                if charges[bit] > 6:
                    charges[bit] -= 1
                    charges[1 - bit] += 1
                else:
                    empty[group, bit] += 1
            assert charges == [x, y]
        assert served == SERVICES and mask == 3
    assert len(prefix) == 1920
    m = profile()[PAIR]
    a, b = np.exp(-m / 32).tolist()
    active = [fit(clocks[h, 1], f) for h, f in enumerate((a, b))]
    baseline = [fit(clocks[h, 0], 1.0) for h in range(2)]
    left, right = active
    p = toward(a, b)
    held = directions[1:].sum(0)
    return dict(
        launch_sha256=initial,
        service_sha256=pin,
        marks=marks_only(suffix),
        questions=sum(map(len, suffix)),
        directions=directions.tolist(),
        funded=funded.tolist(),
        empty=empty.tolist(),
        active=active,
        baseline=baseline,
        posted=m.tolist(),
        predicted=toward(left["factor"], right["factor"]),
        occupancy=panel(held_work, SERVICES, toward(left["factor"], right["factor"])),
        interval=[
            toward(left["interval"][1], right["interval"][0]),
            toward(left["interval"][0], right["interval"][1]),
        ],
        expected=p,
        held=float(held[1] / held.sum()),
        held_gain=float(held @ np.log([2 * (1 - p), 2 * p])),
        held_error=sqrt(log(200) / (2 * int(held.sum()))),
    )


if __name__ == "__main__":
    report = evaluate()
    REPORT.write_text(json.dumps(report, indent=2, allow_nan=False) + "\n", encoding="utf-8")
    print(json.dumps(report))
