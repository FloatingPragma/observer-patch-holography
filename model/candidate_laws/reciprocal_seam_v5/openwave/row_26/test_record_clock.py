"""Audit observable first passages and the two-stop finite spatial identity."""

import json
from itertools import product
from math import isclose, sqrt

import numpy as np
from flint import arb, ctx

from ..row_27.relay_lapse import continuation
from . import record_clock as m


def test_marks():
    for seq in product((1, -1), repeat=9):
        hits = []
        level = 0
        for i, x in enumerate(seq, 1):
            level += x
            if level == len(hits) + 1:
                hits.append(i)
        assert m.marks(seq).tolist() == hits
    assert not m.marks([]).size
    # Equal totals alone leave the first passage times open.
    assert len(m.marks([1] * 12 + [-1] * 8)) == 12
    assert len(m.marks([-1] * 8 + [1] * 12)) == 4


def test_replay_rates_and_waits():
    report = json.loads(m.OUT.read_bytes())
    assert report["source_sha256"] == m.PIN
    assert report["seed"] == m.SEED and report["batch"] == m.BATCH
    doc = m.inputs() if m.SOURCE.exists() else None
    if doc:
        for field in ("manifest", "extract"):
            assert report[field] == doc["registration"][field]
    cases = {}
    for case in report["cases"]:
        lo, hi = case["settings"]
        mode, arm, thin = case["source"], case["arm"], case["thin"]
        assert (lo, hi) in m.PAIRS
        key = (hi, mode, arm, thin)
        assert key not in cases
        if doc:
            counts = doc["channels"][mode]["sites"]
            assert [counts[str(i)][arm]["answers"] for i in (lo, hi)] == case["counts"]
        p = m.forecast(case["counts"], thin)
        assert p == case["prediction"]
        rec = case["record"]
        n = rec["admissions"]
        cases[key] = p, rec
        assert 0 < rec["ties"] < n < rec["attempts"] == m.ATTEMPTS
        assert rec["offers"] > m.ATTEMPTS
        assert -rec["reverse"] <= rec["net"] <= rec["forward"]
        for direction in ("forward", "reverse"):
            err = abs(rec[direction] / n - p[direction + "_per_admission"])
            assert err < m.bound(n) < (0.0037 if thin == 1 else 0.0043)
        assert rec["completed_waits_tested"] == m.WAITS
        for observed, pred in zip(rec["wait_1_3_5"], p["wait_1_3_5"], strict=True):
            assert abs(observed / m.WAITS - pred) < m.bound(m.WAITS) / 2
    assert len(cases) == 9
    base, a = cases[18, "load", "positive", 1]
    halved, b = cases[18, "load", "positive", 2]
    for axis, factor in (("admission", 1), ("attempt", 1 / sqrt(2)), ("offer", 0.5)):
        label = f"forward_per_{axis}"
        assert isclose(halved[label], factor * base[label])
        count = axis + "s"
        assert abs(b["forward"] / b[count] - factor * a["forward"] / a[count]) < 0.002
    _, neg = cases[18, "load", "negative", 1]
    lo_neg = neg["forward"] / neg["admissions"] - m.bound(neg["admissions"])
    hi_pos = a["forward"] / a["admissions"] + m.bound(a["admissions"])
    assert lo_neg > hi_pos


def test_reset_and_round_trip():
    counts = [[1, 2, 8], [5, 1, 6]]
    r = m.simulate(np.random.default_rng(12), counts, attempts=50000)
    assert (
        abs(
            r["forward"] / r["admissions"] - m.forecast(counts)["forward_per_admission"]
        )
        < 0.02
    )
    assert m.simulate(np.random.default_rng(12), counts, attempts=50000) == r
    assert (
        m.forecast(counts[::-1])["reverse_per_admission"]
        == m.forecast(counts)["forward_per_admission"]
    )


def test_two_stops_finite_survival():
    n = 24
    counts = [0] + [1] * (n - 1) + [0]
    for _ in range(2 * n * n):
        counts = continuation(counts)
    more = continuation(counts)
    z = sum(a * b for a, b in zip(counts, more, strict=True))
    with ctx.workprec(192):
        delta = arb.pi() / (2 * n)
        k = arb.pi() / 4
        m0 = (2 * delta).sin() / (2 * delta)
        loss = 1 - arb(sum(more)) / (4 * sum(counts))
        drop = {i: z * loss / (k * counts[i] * counts[i + 1]) for i in range(12, 21)}
        for stop, flux, (i, j) in product((20, 21), (0, 1), m.PAIRS):
            x, d = (i + j) * delta / 2, (j - i) * delta / 2
            r, N, s, c = x.sin(), x.cos(), d.sin(), d.cos()

            def h(site, flux=flux, stop=stop):
                return (
                    flux
                    * (site * delta).cos()
                    * sum(drop[k] for k in range(site, stop))
                )

            lo, hi = h(i), h(j)
            rate = r * c * (hi - lo) / (2 * N * s)
            gain = -r * N**2 * (r**2 - s**2) / (r**2 * (1 - 2 * s**2))

            def estimate(
                slope, scale=gain / c, offset=gain * r**2 * (lo + hi) / (2 * c * N**2)
            ):
                return scale * slope + offset

            by_clock = estimate(rate)
            by_space = (
                flux
                * sum(drop[k] for k in range(i, j))
                / (
                    2 * (2 * delta * i).cos() / (2 * delta * i).sin()
                    - 2 * (2 * delta * j).cos() / (2 * delta * j).sin()
                )
            )
            assert abs(by_clock - by_space) < arb("1e-45")
            assert abs(by_clock - m0 * flux) < arb("1e-14")
            for extra in ((lo + hi) / 2, lo + hi):
                if flux:
                    assert estimate(rate + extra) < m0 - arb(".1")
                else:
                    assert estimate(rate + extra) == 0
