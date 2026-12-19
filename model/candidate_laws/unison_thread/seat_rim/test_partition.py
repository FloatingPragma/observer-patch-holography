"""Replay all interval inputs and audit all settled local reports, independently of the reader."""

from hashlib import sha256
from io import BytesIO
from itertools import product
import json
from math import erf, prod, sqrt
from statistics import NormalDist
from unittest.mock import patch
from zipfile import ZipFile

import numpy as np

from model.candidate_laws.unison_thread.seat_rim import test_trials as base

HERE = base.HERE
VIEW = HERE / "partition_view"
NORMAL = NormalDist()
CASES = list(product(range(2), (-1, 1), range(3), range(3), range(3), range(2)))


def parameters(m, arm):
    q, k = base.width(m, int(arm == 1))
    return (0.95 if arm == 2 else q), k


def cells(config):
    m, h, g, u, v, f = config
    ref, match = base.width(m, 0)[1], base.width(m, 1)[1]
    gate = [0, 0.05, 0.25, 1]
    side = [0, NORMAL.cdf(-ref), NORMAL.cdf(-match), 1]
    return [
        (0, 1, *gate[g : g + 2]),
        (7, h, *side[u : u + 2]),
        (2, h, *side[v : v + 2]),
        (base.EDGES[0], 1, f / 2, (f + 1) / 2),
    ]


def restrict(pair, sign, lower, upper):
    # Invert the conditional CDF of the contrast, holding the sum fixed.
    z = sign * (pair[0] - pair[1]) / sqrt(2)
    p = lower + NORMAL.cdf(z) * (upper - lower)
    assert lower < p < upper
    shift = sign * (NORMAL.inv_cdf(p) - z) / sqrt(2)
    pair += [shift, -shift]


def offers(i, d, win, edge):
    triple, arm = divmod(i, 3)
    config = CASES[triple]
    q, k = parameters(config[0], arm)
    _, _, words, _, tape, mean = base.original()
    stream = np.random.default_rng([base.SEED, 182, triple])
    chosen = stream.standard_normal((2, 13))
    noise = stream.standard_normal(1128)[-480:]
    tail = stream.standard_normal((len(win) - 5, 2088))[:, :960].reshape(-1, 2, 480)
    flips = 0
    splits = cells(config)
    for j, sign, lo, hi in splits[:3]:
        pair = chosen[:, j]
        restrict(pair, sign, lo, hi)
        z = sign * (pair[0] - pair[1]) / sqrt(2)
        if -(NORMAL.inv_cdf(q) if j == 0 else k) < z < 0:
            pair[:] = pair[::-1]
            flips += 1
    j, sign, lo, hi = splits[3]
    restrict(tail[0, :, j], sign, lo, hi)
    expected = tape["lo"][:5] > tape["hi"][:5]
    expected[4, base.EDGES] = chosen[0] > chosen[1]
    assert np.array_equal(win[:5], expected)
    assert np.array_equal(win[5:], tail[:, 0] > tail[:, 1])
    h, slot = np.where(np.arange(320)[:, None] < tape["lab"][4])

    def gain(w):
        v = w[4, h, slot].astype(int)
        return v // 3 % 3 - v // 27

    updated = mean[5].copy()
    updated[edge[4, h, slot]] += gain(d["word"]) - gain(words)
    np.testing.assert_allclose(
        d["close"], updated + sqrt(3) * noise, atol=1e-13, rtol=0
    )
    for row, name in enumerate(("lo", "hi")):
        five = mean[4, base.EDGES] + sqrt(6) * chosen[row]
        six = (updated + sqrt(6) * tail[0, row])[base.EDGES]
        np.testing.assert_allclose(d[name], [five, six], atol=5e-13, rtol=0)
    return flips


def axis_zero(i):
    triple, arm = divmod(i, 3)
    m, h, *_ = CASES[triple]
    return m, arm, 0, h, triple


def audit(packets):
    totals = np.zeros((2, 2, 3, 4))
    swaps = np.zeros(3, int)
    hidden = np.zeros(3, int)
    rows = []
    # Only the offer distribution and the axis schedule change. Reuse the
    # independently written word, appointment, seat and settlement checks.
    with (
        patch.object(base, "offers", offers),
        patch.object(base, "specification", axis_zero),
    ):
        for i, d, n in packets:
            x, y, z, score, wrong, blank, gap, flips, margin = base.check(i, d, n)
            t, arm = divmod(i, 3)
            cfg = CASES[t]
            m, h, g, u, v, f = cfg
            p = prod(hi - lo for _, _, lo, hi in cells(cfg))
            gate = g >= (2 if arm == 0 else 1)
            threshold = 2 if arm == 1 else 1
            assert (x is not None) == gate
            assert (base.direction(base.FIRST.index(y), 0) == h) == (u >= threshold)
            if gate:
                assert (base.direction(base.DOUBLE.index(x), 0) == h) == (
                    v >= threshold
                )
                assert (score == 1) == ((u >= threshold) == (v >= threshold))
            else:
                assert score == 2 * f - 1
            if arm:
                assert z == rows[-1]["answer"]
            totals[m, int(h > 0), arm] += [p, p * score, score > 0, gate]
            swaps[arm] += flips
            hidden += blank
            rows.append(
                dict(
                    key=f"{i:03}",
                    writes=n,
                    zero=y,
                    other=x or 0,
                    answer=z,
                    score=score,
                    weight=p,
                    control=wrong,
                )
            )
    return rows, totals, swaps, hidden


def packets():
    meta = json.loads((VIEW / "manifest.json").read_bytes())
    assert (
        meta["partition"]
        == sha256((HERE / "PARTITION_PLAN.md").read_bytes()).hexdigest()
    )
    original = json.loads((HERE / "view/manifest.json").read_bytes())
    for name in (
        "rim",
        "convention",
        "source",
        "prior",
        "kernel",
        "collider",
        "settings",
    ):
        assert meta[name] == original[name]
    # Each raw triple uses its own stream. Two arms within a triple must
    # have an identical full history exactly when their directed inputs agree.
    inputs, histories = {}, {}
    keys = [f"{i:03}" for i in range(648)]
    assert list(meta["cases"]) == keys
    with ZipFile(VIEW / "recordings.zip") as archive:
        assert archive.namelist() == [k + ".npz" for k in keys]
        for i, key in enumerate(keys):
            case = meta["cases"][key]
            assert case["setting"] == [*CASES[i // 3], i % 3]
            assert case["strict"] == 41
            n = case["writes"]
            seals = case["seals"]
            assert [s["receiver"] for s in seals] == [0, 319, 294, 258]
            assert all(
                s["last_repair"] == n < s["last_receipt"] == s["seal"] - 1
                for s in seals
            )
            assert len({s["active_sha256"] for s in seals}) == 1
            payload = archive.read(key + ".npz")
            assert sha256(payload).hexdigest() == case["file"]
            with np.load(BytesIO(payload)) as f:
                d = dict(f)
            draw = d["lo"][0].tobytes(), d["hi"][0].tobytes()
            full = case["full"]
            assert inputs.setdefault(draw, (i // 3, full)) == (i // 3, full)
            assert histories.setdefault(full, draw) == draw
            yield i, d, n
    assert len(histories) == 408


def test_interval_integration_on_local_reports():
    rows, totals, swaps, hidden = audit(packets())
    assert swaps.tolist() == [204, 132, 276]
    assert hidden.tolist() == [
        99,
        175,
        141,
    ]  # omission of the next order at 294, 0, 258
    pub = json.loads((HERE / "partition.json").read_bytes())
    assert pub["n"] == len(rows) == 648
    assert pub["writes"] == sum(r["writes"] for r in rows)
    assert pub["columns"] == ["index", "local0", "local294", "score"]
    assert pub["comparisons"] == [
        [int(r["key"]), r["zero"], r["other"], r["score"]] for r in rows
    ]
    # Independent direct quadrature fixed the matched width in base.width().
    # Neither mass normalization nor any of these estimates uses the forecast.
    scores = np.array([r["score"] for r in rows]).reshape(2, 2, 54, 3)
    weights = np.array([r["weight"] for r in rows]).reshape(2, 2, 54, 3)
    assert np.array_equal(weights, weights[:, :, :, [2, 0, 1]])
    assert len(pub["groups"]) == 4
    for j, group in enumerate(pub["groups"]):
        m, side = divmod(j, 2)
        assert (group["size"], group["polarity"]) == (m, 2 * side - 1)
        for arm, label in enumerate(("reference", "matched", "angle")):
            mass, weighted, positives, gates = totals[m, side, arm]
            assert abs(mass - 1) < 1e-14
            assert positives == (28, 29, 29)[arm]
            assert gates == (18, 36, 36)[arm]
            q, k = parameters(m, arm)
            expected = q * erf(k / sqrt(2)) ** 2
            summary = group["arms"][label]
            assert positives == summary["positive"]
            assert abs((2 * positives - 54) / 54 - summary["unweighted"]) < 1e-14
            assert abs(weighted - expected) < 1e-11
            assert abs(summary["observed"] - weighted) < 1e-14
            assert abs(summary["expected"] - expected) < 1e-14
            assert abs(summary["error"] - (weighted - expected)) < 1e-14
            if arm:
                delta = scores[m, side, :, arm] - scores[m, side, :, 0]
                change = weights[m, side, :, arm] @ delta
                shift = group["differences"][label]
                assert shift["representative_changes"] == np.count_nonzero(delta)
                assert abs(change - shift["change"]) < 1e-14
                assert abs(change - shift["expected"]) < 1e-11
                assert abs(shift["change"] - shift["expected"] - shift["error"]) < 1e-14
        # Equal weights conflate the two different test arms. With the input
        # masses they separate, at the same q, for every polarity and size.
        assert scores[m, side, :, 1].sum() == scores[m, side, :, 2].sum()
        assert totals[m, side, 0, 1] < totals[m, side, 1, 1] < totals[m, side, 2, 1]


def test_same_score_different_stream_is_rejected():
    # Same closed gate and negative fallback, different interval on 213–294.
    # Substituting one complete recording for the other must fail even though
    # prediction and score are identical.
    with ZipFile(VIEW / "recordings.zip") as archive:
        with np.load(BytesIO(archive.read("006.npz"))) as f:
            record = dict(f)
    n = len(record["word"])
    assert audit([(6, record, n)])[0][0]["score"] == -1
    with np.testing.assert_raises(AssertionError):
        audit([(0, record, n)])
