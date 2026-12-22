"""Independent spectral, funding, decoding and archive checks for Cycle."""

from io import BytesIO
from math import cos, exp, pi, sin, sqrt

import numpy as np
import pytest
from scipy.stats import binom

from . import memory, reader, records, run


def prepared(d, w):
    sim = memory.Cycle(np.ones(20, int))
    sim.reserve2.fill(6 + d)
    sim.reserve2[5] += w
    sim.energy2 = sim.total()
    return sim


def test_funding_and_reverse():
    sim = prepared(0, 0)
    for w in (-1, 1, 33):
        with pytest.raises(ValueError):
            sim.debit(w)
    sim.debit(0)
    with pytest.raises(ValueError):
        sim.debit(0)
    sim.deposit(0)
    with pytest.raises(ValueError):
        sim.deposit(0)
    with pytest.raises(ValueError):
        sim.directions()
    sim = prepared(0, 32)
    sim.debit(32)
    sim.deposit(13)
    sim.debit(32, 13)
    sim.deposit(5)
    assert sim.reserve2.tolist() == prepared(0, 32).reserve2.tolist()
    phases = memory.twist(0.4)
    np.testing.assert_allclose(phases.ravel()[memory.layout()[1]], phases.conj())
    assert np.all((phases == 1).sum(axis=1) == 1)


def test_exact_uniform_dispersion():
    for d, w in run.PANELS:
        sim = prepared(d, w)
        sim.debit(w)
        v = sim.directions()
        p = exp((sqrt(5) - 3) / 32 - d / 64)
        theta = p * w / 64
        h = p * p * (sin(theta) / theta if w else 1)
        np.testing.assert_allclose(memory.launch(v), v / sqrt(20), atol=2e-15, rtol=0)
        for t in (0, -1 / 64, pi / 3):
            omega = np.arccos(cos(theta) - 2 * h * (1 - cos(t)) / 3)
            for n in (1, 19, 256):
                probs = memory.flight(v, t, n)
                np.testing.assert_allclose(
                    probs[:20], cos(n * omega) ** 2 / 20, atol=2e-13, rtol=0
                )
                assert abs(probs[20:].sum() - sin(n * omega) ** 2) < 3e-12


def test_exact_limits_and_aliases():
    n = run.SHOTS
    for k in (0, 1, 190, 1024, 1950, n - 1, n):
        a, b = reader.limits(k, n)
        if k:
            assert binom.sf(k - 1, n, a) == pytest.approx(reader.TAIL, abs=5e-13)
        if k < n:
            # At k=n-1 one ulp in b changes b**n by almost n ulps.
            assert binom.cdf(k, n, b) == pytest.approx(reader.TAIL, abs=5e-13)
    for angle in (0, 0.015, pi / 4, 0.96, pi / 2):
        hits = [round(n * sin(j * angle) ** 2) for j in run.STOPS]
        assert any(a <= angle <= b for a, b in reader.invert(hits))
    with pytest.raises(ValueError):
        reader.invert([0, n] + [0] * 7)


def test_short_publication_and_missing_receiver():
    book = run.run((0, 0, 1, 2), 4)

    def packed():
        return BytesIO(
            b"".join(len(book[i]).to_bytes(4, "little") + book[i] for i in range(20))
        )

    assert records.counts(packed(), records.positions(), 2, 4)[3] == 0
    book[0] = book[0][:-1]
    with pytest.raises(ValueError):
        records.counts(packed(), records.positions(), 2, 4)


def test_all_panels():
    digest, panels = records.read()
    assert digest == "c09e027bff0491c4401227b2903aa2cdbe193e6bea1d7c77dac135033df29078"
    assert sum(row[2] for row in panels) == 318135
    failures = []
    null = {}
    for (d, w), (anon, paid, _) in zip(run.PANELS, panels, strict=True):
        assert paid == (reader.TOTAL if d + w else 0)
        r = reader.estimate(*anon)
        for key in ("work", "rest", "inertia"):
            a, b = r[key]
            assert a <= w / 64 <= b
            if w == 1:
                assert (a <= 0) == (key == "work" and d == 16)
        p = exp((sqrt(5) - 3) / 32 - d / 64)
        assert r["p"][0] <= p <= r["p"][1]
        if w == 0:
            null[d] = r["h"]
        assert (r["h"][1] < null[d][0]) == (w >= 16)
        if r["scale"][0] > r["p"][1] ** 2:
            failures.append((d, w))
    assert failures == list(run.PANELS)[:6]


def test_no_common_clock_factor():
    """Same circuit turn, simultaneous bounds, all surviving frequency branches."""
    _, panels = records.read()
    rates = {0: [], 16: []}
    unpaid = {}
    for (d, w), (counts, _, _) in zip(run.PANELS, panels, strict=True):
        fit = reader.estimate(*counts)
        rates[d].append(fit["p"])
        if w == 0:
            unpaid[d] = fit["branches"][2]
    # Debit removes the entire packet before the first question.
    for intervals in rates.values():
        assert max(x[0] for x in intervals) <= min(x[1] for x in intervals)
    lower = max(x[0] for x in rates[16]) / min(x[1] for x in rates[0])
    upper = max(x[1] for x in unpaid[16]) / min(x[0] for x in unpaid[0])
    assert lower > 0.77113
    assert upper < 0.77033
    assert lower - upper > 0.00081
