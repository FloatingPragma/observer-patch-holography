from hashlib import sha256
import gzip
import json

import numpy as np
from flint import arb, ctx
from scipy.stats import binom

from . import read, run
from ...duet_watch.balance.check import redeemed
from ...duet_cycle.memory import RINGS


def test_uniform_error_budget():
    with ctx.workprec(128):
        p = ((arb(5).sqrt() - 4) / 32).exp()
        r = (-arb(1) / 16).exp()
        h = 2 * r / (1 + r)
        c = (20 / (19 + 1 / r)).sqrt()
        s = 4 * arb("0.04").sin() ** 2 / 3
        t = arb(1) / 4
        gap = (
            r * h * (1 - arb(5).sqrt() / 3 - 4 * arb("0.04").sin() / 3)
            - s
            - t * (1 - r * r)
        )
        residual2 = (
            ((1 - r * h) * s + t * (1 - r * r)) ** 2 / r + 2 * (1 - h) ** 2 * s / 3
        ) / 20
        assert gap > arb("0.151") and residual2.sqrt() < arb("0.00684")
        u = residual2 / gap**2
        change = (2 * u / (1 + (1 - u).sqrt())).sqrt()
        assert change < arb("0.046")
        contact = (1 - c * p * h.sqrt() * arb("0.04").cos()) ** 2 / 2
        even = arb(1) / 2
        low = c * (1 - p * p * (even + t / 4)).sqrt()
        high = (1 - p * p * (2 + h) / 6).sqrt()
        special = (1 / r - p * p * h / 2).sqrt()
        err = max(abs(low - even.sqrt()), abs(high - even.sqrt()))
        ev = (19 * err**2 + max(err, abs(special - even.sqrt())) ** 2) / 20
        close = (contact + ev).sqrt()
        assert close < arb("0.067")
        assert 4 * (change + close) ** 2 / (1 - (s + t) / 4) < arb("0.055")


def records():
    raw = gzip.decompress(run.ARCHIVE.read_bytes())
    assert (
        sha256(raw).hexdigest()
        == "531d82b8221936727a59552b48accf5daf8fc587ee200916643d6e05b4ca4fe2"
    )
    return json.loads(raw)


def test_all_integer_cuts_and_blind_withdrawals():
    for j in range(32):
        assert abs(read.certify(j, read.setting(j)) - j - 0.5) < 1e-5
    assert 3 * 7 * len(read.STOPS) <= 1000
    forecast = []
    for panel in records():
        sequence = iter(panel["books"][5]["settings"])

        def measure(turn):
            recorded, slots = next(sequence)
            assert recorded == turn
            return [r[3] for r in slots]

        a, b = read.search(measure(0), measure)
        assert next(sequence, None) is None
        assert [a, b] == panel["interval"] and a == b
        forecast.append(a)
        assert [len(r["transfers"]) for r in panel["receipts"]] == [0, 4]
    assert forecast == [redeemed(row["books"]) for row in records()]
    assert sorted(forecast) == [7, 20, 32]


def projected(w, angle, p):
    """Independent 20 by 20 calculation without invoking the exchange routine."""
    graph = read.run.layout()[0]
    positives = {(i, k) for ring in RINGS for i, k in zip(ring, ring[1:] + ring[:1])}
    rates = np.full(20, p)
    if angle:
        rates[13] *= np.exp(-1 / 16)
    d = np.zeros((20, 20), complex)
    z = np.zeros(20, complex)
    for i, adj in enumerate(graph):
        a = 0
        for j in adj:
            turn = angle * (int((i, j) in positives) - int((j, i) in positives))
            v = rates[i] ** 2 * rates[j] / (3 * (rates[i] + rates[j]))
            a += v
            d[i, j] = (
                np.exp(1j * turn)
                * (rates[i] * rates[j]) ** 1.5
                / (3 * (rates[i] + rates[j]))
            )
            z[i] += np.sqrt(v / 120) * np.exp(0.5j * turn)
        odd = (rates[i] * w / 128) ** 2
        even = 1 - a - odd
        d[i, i] = even - odd
        z[i] += np.sqrt(even / 40)
    vals, vectors = np.linalg.eigh(d)
    weights = 2 * abs(vectors.conj().T @ z) ** 2 / (1 + vals)
    n = np.asarray(read.STOPS)
    amp = (
        np.cos(np.outer(n, np.arccos(vals))) @ weights
        + (1 - sum(weights)) * (-1.0) ** n
    )
    return np.arccos(vals[-1]), np.clip(amp**2, 0, 1)


def test_full_distributions_and_source_controls():
    misses = np.zeros((3, 2), int)
    p = np.exp((np.sqrt(5) - 3) / 32 - 2 / 64)
    for panel in records():
        books = panel["books"]
        w = redeemed(books)
        for k, (turn, slots) in enumerate(books[5]["settings"]):
            assert all(b["settings"][k][0] == turn for b in books)
            counts = np.asarray([b["settings"][k][1] for b in books])
            assert (counts.sum(axis=(0, 2)) == read.SHOTS).all()
            hits = [r[3] for r in slots]
            lo, hi = read.frequency(hits)
            angle = turn / 1e9
            omega, probs = projected(w, angle, p)
            assert lo < omega < hi
            assert np.min(binom.cdf(hits, read.SHOTS, probs)) >= 0.01 / 2000
            assert (
                np.min(binom.sf(np.array(hits) - 1, read.SHOTS, probs)) >= 0.01 / 2000
            )
            if not k:
                a, b = lo, hi
                continue
            assert hi < a or lo > b
            rates = p * np.exp(-np.array([0, 1, 1 / 20]) / 16)
            rival = 2 * np.arcsin(
                rates * np.sqrt((w / 64) ** 2 + 4 * np.sin(angle / 2) ** 2 / 3) / 2
            )
            misses[:, 0] += (rival < lo) | (hi < rival)
            misses[:, 1] += (rival > 2 * np.arcsin(p * w / 128)) != (lo > b)
    np.testing.assert_array_equal(misses, [[15, 10], [15, 5], [10, 1]])
