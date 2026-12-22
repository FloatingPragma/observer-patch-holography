from copy import deepcopy

import numpy as np
import pytest

from . import check, reader, run


def test_reports_and_rival_rates():
    panels = check.records()
    r = check.verify(panels)
    assert r["misses"] == [0, 61, 89]
    assert r["widest_work"] < 1.012 and r["widest_rate"] < 0.00344
    assert sorted(x for _, a, b in run.PAIRS for x in (a, b)) == list(range(20))
    for panel in panels:
        assert len(panel["digests"]) == 13
        assert len(panel["repairs"]) == 10
        assert all(
            len(bills) == 4 and all(bill[0] == "strict" for bill in bills)
            for bills in panel["repairs"]
        )


def test_separated_inputs_and_bad_records():
    first = check.records()[0]["books"]
    early = np.array([b["early"] for b in first])
    inputs = (run.PAIRS, run.layout()[0], run.SHOTS, run.LATE)
    w = reader.predict(early, *inputs)[2]
    altered = deepcopy(first)
    offers = next(b["offers"] for b in altered if "offers" in b)
    offers[2].pop(0)
    assert check.redeemed(altered) == w - 1
    assert reader.predict(np.array([b["early"] for b in altered]), *inputs)[2] == w
    offers[2].pop()
    with pytest.raises(ValueError):
        check.redeemed(altered)
    early[0, 0, 4] += 1
    with pytest.raises(ValueError):
        reader.predict(early, *inputs)
    with pytest.raises(ValueError):
        reader.read([0], [1], 100)
    with pytest.raises(ValueError):
        reader.resolve(np.array([[2.1], [4.5]]))


def test_independent_recurrence_and_local_inverse():
    rng = np.random.default_rng(998)
    graph = run.layout()[0]
    reserves = rng.integers(6, 15, 20)
    for w in (0, 1, 16, 32):
        sim, _ = run.prepare(
            rng, [(0, 1, 1), (3, 4, -1), (10, 11, 1), (12, 13, -1)], reserves, 1, w
        )
        p = np.array(
            [
                sim.readiness_amplitudes(
                    sim.readiness_prices(i, sim.store_levels(i))[0]
                )[0][4]
                for i in range(20)
            ]
        )
        stops = [2, 3, 6, 7, *run.LATE]
        law = run.probabilities(sim, run.PAIRS[0], stops)
        for h in range(3, 20):
            np.testing.assert_allclose(
                reader.forecast(p, w, graph, stops, h),
                [law[n].reshape(20, 5)[h].sum() for n in stops],
                atol=2e-13,
                rtol=0,
            )
        # Exact two-step fractions before sampling, for each illuminated contact.
        for i in (0, 2):
            row = law[2].reshape(20, 5)
            f = sum(row[j, graph[j].index(i)] for j in graph[i] if j != 1)
            t = 2 * np.arcsin(np.sqrt(row[i, 4] / np.sqrt(f)))
            assert np.isclose(t, p[i] * w / 64, rtol=0, atol=2e-14)
            assert np.isclose(
                1.5 * np.sqrt(f) / np.sinc(t / np.pi), p[i] ** 2, rtol=0, atol=2e-14
            )
