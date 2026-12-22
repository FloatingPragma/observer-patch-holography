"""Infer a curvature and a fourth current from three directed count contrasts."""

import gzip
from hashlib import sha256
from itertools import product
import json

from flint import arb, ctx
import numpy as np

from .run import ARCHIVE, REPEATS, SHOTS, TURNS
from ...duet_cycle.memory import twist
from ...duet_watch.balance.check import redeemed

SHA = "702521874bb753cf2312d39e0c1261e99579ce4f5f12098352903014d4d96cbc"
SINGLE = np.sqrt(2 * np.log(112 / 0.004) / SHOTS) + 1e-6
CONTRAST = np.sqrt(np.log(56 / 0.004) / SHOTS) + 1e-6
READY = np.sqrt(np.log(14 / 0.002) / (2 * REPEATS))


def records():
    raw = gzip.decompress(ARCHIVE.read_bytes())
    if sha256(raw).hexdigest() != SHA:
        raise ValueError("Check replay")
    return json.loads(raw)


def signed(counts):
    counts = np.asarray(counts)
    if counts.ndim != 3 or counts.shape[0] != 20 or counts.shape[2] != 5:
        raise ValueError("Missing listener or slot")
    if np.any(counts < 0) or np.any(counts.sum(axis=(0, 2)) != SHOTS):
        raise ValueError("Incomplete histogram")
    direction = np.sign(twist(1).imag)
    return np.einsum("ijk,ik->j", counts[:, :, :3], direction).reshape(-1, 2) / SHOTS


def vertex(contrast):
    """Roots -x and y, and the current at the fourth turn."""
    s = [(arb(t) / 2).sin() ** 2 for t in TURNS]
    a = b = c = arb(0)
    for i, current in enumerate(contrast):
        u, v = s[(i + 1) % 3], s[(i + 2) % 3]
        scale = arb(TURNS[i]).sin() / (arb(current) * (s[i] - u) * (s[i] - v))
        a += scale
        b -= scale * (u + v)
        c += scale * u * v
    if not (a < 0 and c > 0):
        raise ValueError("Unresolved roots")
    h = (b + (b * b - 4 * a * c).sqrt()) / 2
    q = a * s[3] ** 2 + b * s[3] + c
    if not q > 0:
        raise ValueError("Unresolved fourth current")
    return c / h, -h / a, arb(TURNS[3]).sin() / q


def forecast(counts):
    """Only the first six histograms enter. No price, offers or slot timing."""
    pairs = signed(counts)
    if pairs.shape != (3, 2):
        raise ValueError("Need three pairs")
    j = (pairs[:, 0] - pairs[:, 1]) / 2
    if min(j) <= CONTRAST:
        raise ValueError("Unresolved current")
    with ctx.workprec(128):
        corners = [
            vertex(j + CONTRAST * np.array(signs))
            for signs in product([-1, 1], repeat=3)
        ]
        if any(not v.rad() < 1e-15 for corner in corners for v in corner):
            raise ArithmeticError("Insufficient precision")
        x, y, fourth = np.asarray(corners, float).T

    # Outward padding covers the final float conversions on this domain.
    def bounds(z):
        return np.array([min(z) - 1e-10, max(z) + 1e-10])

    x, y = bounds(x), bounds(y)
    if x[0] <= 0 or y[0] <= 1:
        raise ValueError("Ambiguous physical branch")
    amount = 128 * np.sqrt(x / 3)
    rate = np.sqrt(3 / (x + y))[::-1]
    angular = amount * np.sqrt(y / (x + y))
    ratio = np.sqrt(y / (x[::-1] + y))
    return dict(
        amount=amount, rate=rate, angular=angular, fourth=bounds(fourth), ratio=ratio
    )


def audit(books, pred):
    currents = signed([b["slots"] for b in books])
    if max(abs(currents.sum(axis=1))) > 2 * SINGLE:
        raise ValueError("Failed reversal")
    lo, hi = pred["fourth"]
    if any(not lo - SINGLE <= j <= hi + SINGLE for j in currents[3] * [1, -1]):
        raise ValueError("Missed held turn")
    observed = books[5]["ready"][2] / REPEATS
    lo, hi = pred["rate"]
    if not lo - READY <= observed <= hi + READY:
        raise ValueError("Missed stationary rate")
    w = redeemed(books)
    lo, hi = pred["amount"]
    if not np.ceil(lo) == w == np.floor(hi):
        raise ValueError("Wrong or ambiguous payment")
    return w


if __name__ == "__main__":
    for panel in records():
        books = panel["books"]
        pred = forecast([b["slots"][:6] for b in books])
        print(audit(books, pred), {k: v.round(6).tolist() for k, v in pred.items()})
