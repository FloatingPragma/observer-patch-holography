"""Clock decoding, custody, independent propagator and limits of the change."""

from base64 import b64decode
from copy import deepcopy
import gzip
import json
from math import asin, exp, sin, sqrt

import numpy as np
import pytest

from model.candidate_laws.duet.experiments.duet_paid import read, release
from . import execute, forecast, local, measure


def saved(name):
    raw = (execute.BASE / name).read_bytes()
    if name.endswith(".gz"):
        raw = gzip.decompress(raw)
    return json.loads(raw)


def nominal(s):
    def angle(q):
        return asin(exp((3 + sqrt(5) - q) / 64))

    return 2 * sin((angle(14 - s) - angle(14 + s)) / 2) / measure.C


def test_recompute_both_experiments():
    field = forecast.report()
    read.compare(json.loads(json.dumps(field)), saved("results.json"))
    assert (
        field["sha256"]
        == "f40501bcf76cc3eb87da750c2276220525941812475a794356e77360cdd2cfa6"
    )
    for panel in field["panels"]:
        for i, (r, t) in enumerate(zip(panel["ranges"], panel["truth"], strict=True)):
            assert r["allowed"] == [t] and r["chosen"] == t
            expected = [15, 17] if (panel["setting"], i) == ("strong", 13) else [t, t]
            assert r["grid"] == expected
    for p in field["scores"] + field["later"]:
        assert p["gains"]["direct"] > p["gains"]["flat"]
        assert abs(p["gains"]["menu"]) < 1e-8
    for p in field["scores"]:
        if p["setting"] in ("AA", "BB"):
            assert abs(p["gains"]["native"]) < 1e-8
        else:
            assert p["gains"]["native"] < 0
    result = measure.report()
    read.compare(json.loads(json.dumps(result)), saved("measured.json"))
    assert (
        result["sha256"]
        == "a5605625a4cdca5a90264c30fb0d1adba69f18d8138792e77d60f6b019e3448f"
    )
    assert len(result["scores"]) == len(field["scores"]) == 24
    for panel in result["scores"]:
        if panel["split"]:
            assert min(panel["gains"][k] for k in ("zero", "reversed")) > 0
    for p in result["counts"] + result["pooled"]:
        low, high = p["interval"]
        assert low <= nominal(p["split"]) <= high
        assert (low == 0) == (p["split"] == 0)
    ranges = [p["interval"] for p in result["pooled"]]
    assert ranges[0][1] < ranges[1][0] < ranges[1][1] < ranges[2][0]


def test_gate_response_for_every_level_and_replay():
    rows = saved("records.json.gz")
    for index, (name, prep, groups) in enumerate(rows):
        rng = np.random.default_rng([execute.SEED, index])
        sim, fresh = execute.opening(name, rng)
        assert fresh == prep
        assert sim.face_homes == [tuple(face) for face in forecast.book()[1]]
        for expected in groups[0][1][:2]:
            assert execute.flight(sim, 0, rng) == expected
        free, writing, _ = forecast.opening(name, prep)
        sim.debit()
        for h in range(20):
            levels = sim.store_levels(h)
            prices, _ = sim.readiness_prices(h, levels)
            p, (a, b) = sim.readiness_amplitudes(prices)
            np.testing.assert_allclose(abs(a) ** 2 + abs(b) ** 2, 1, rtol=0, atol=2e-15)
            base = sim.readiness_amplitudes([(n - free[h], m) for n, m in levels])[0]
            np.testing.assert_allclose(
                p / base, exp(-(free[h] + writing[h]) / 64), rtol=0, atol=2e-15
            )
        sim.deposit(5)
    sample = deepcopy(next(r for r in rows[0][2][0][1] if r[3]))
    assert forecast.verify_return(rows[0][1]["prices"], (0, 1), sample)[0] > 0
    sample[3][0][-1][2] += 1
    with pytest.raises(AssertionError):
        forecast.verify_return(rows[0][1]["prices"], (0, 1), sample)


def test_short_release_and_counts_without_clock_or_prior():
    rows = saved("local.json.gz")
    for i, (_, home, prep, _, _, groups, _) in enumerate(rows):
        fresh = local.run(i, count=64)
        assert fresh[1:3] == [home, prep]
        for (_, ref, _), (_, one, _) in zip(groups, fresh[5], strict=True):
            assert b64decode(one) == b64decode(ref)[:64]
    assert measure.observe(0, 0, 12)["interval"] == [0.0, None]
    assert measure.observe(1, 0, 12)["interval"][1] is None
    assert forecast.identify(0, 13824)["grid"][1] is None
    assert forecast.identify(13824, 13824)["allowed"] == []
    with pytest.raises(ValueError):
        forecast.counts([[31] * 12])
    with pytest.raises(ValueError):
        forecast.counts([[32] * 12] * 4608)
    with pytest.raises(ValueError):
        forecast.forecast([[0] * 12] * 4608)


def test_same_arrivals_and_distinct_reserves():
    stored = saved("results.json")["panels"]
    for a, b in ((0, 4), (1, 2), (3, 5)):
        assert stored[a]["truth"] == stored[b]["truth"]
    for panel in stored:
        posts = tuple(panel["truth"])
        rates = np.exp(-np.asarray(posts) / 64)
        for s in (0, 4, 8):
            direct = np.array(release.arrival(5, posts, s)).reshape(20, 5).sum(axis=1)
            np.testing.assert_allclose(
                measure.address(rates, nominal(s)), direct, rtol=0, atol=3e-10
            )
            np.testing.assert_allclose(
                forecast.response(rates, s), direct, rtol=0, atol=3e-10
            )


def test_mixed_profiles_gap_and_local_source_sensitivity():
    rates = np.exp(-np.arange(20) / 64)
    blank = measure.field(rates, 0.0)
    np.testing.assert_allclose(blank @ (1 / rates), 0.0, rtol=0, atol=2e-17)
    for s in (4, 8):
        gap = nominal(s)
        a = measure.field(rates, gap)
        np.testing.assert_allclose(
            a - blank, np.diag((gap * measure.C * rates / 16) ** 2), rtol=0, atol=3e-18
        )
        values, vectors = np.linalg.eigh(a)
        assert values[1] > values[0] > 0
        for home in (0, 5, 13, 19):

            def changed(delta):
                new = rates.copy()
                new[home] *= exp(delta)
                return np.linalg.eigvalsh(measure.field(new, gap))

            dt = 1e-5
            slope = (changed(dt)[0] - changed(-dt)[0]) / (2 * dt)
            np.testing.assert_allclose(
                slope, 2 * values[0] * abs(vectors[home, 0]) ** 2, atol=3e-12, rtol=1e-6
            )
            # One extra local half is a finite reduction in rate.
            assert np.all(changed(-1 / 64) <= values + 1e-16)


def test_additive_phase_clock_fails_even_on_uniform_profiles():
    r = exp(-16 / 64)
    ratios = []
    for split in (4, 8):
        x = measure.C * nominal(split) / 32
        # Compare the projected constant mode with the local slot calculation.
        pair = []
        for rate in (1.0, r):
            rates = np.full(20, rate)
            a = measure.field(rates, nominal(split))
            state = np.ones(20) / sqrt(20)
            angle = 2 * asin(sqrt(float(state @ a @ state)) / 2)
            expected = 2 * asin(rate * x)
            assert abs(angle - expected) < 1e-14
            pair.append(angle)
        ratios.append(pair[1] / pair[0])
    assert 0 < ratios[1] < ratios[0] < r
    assert ratios[0] - ratios[1] > 1e-5


def test_last_receiver_forecast_uses_only_previous_questions():
    rows = saved("records.json.gz")
    prior = saved("results.json")["later"]
    for row, expected in zip(rows, prior, strict=True):
        surveys = [shot[0] for _, group in row[-1][:2] for shot in group]
        data, _ = forecast.forecast(surveys, blocks=2)
        assert data["trials"] == 9216 and data["hits"] == expected["hits"]
        assert [p["chosen"] for p in data["ranges"]] == expected["chosen"]
        with pytest.raises(ValueError):
            forecast.forecast(surveys + [row[-1][2][1][0][0]], blocks=2)
