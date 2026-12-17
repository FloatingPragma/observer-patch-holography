"""The observer inverses receive late products only."""

import json

import numpy as np
import pytest

from . import drift_blind as d


def test_receipt():
    result = d.run()
    receipt = json.loads((d.t.HERE / "drift_blind.json").read_bytes())
    assert result["pulse_taps_sha256"] == receipt["pulse_taps_sha256"]
    assert result["trajectory"]["nonplanar"] == 1196
    assert result["trajectory"]["max_velocity_difference"] < 0.000009
    assert result["matched"]["max_position_difference"] < 3e-10
    assert result["electric"]["next_total_variation"] > 0.505
    assert result["electric"]["different_pair_paths"] == 365
    assert [row["early"]["single_arrival_excluded"] for row in result["homes"]] == [
        3346,
        2906,
    ]


def test_hidden_register_replay():
    generated, order, start = d.t.tape()
    with np.load(d.t.FILE, allow_pickle=False) as raw:
        for key, row in generated.items():
            np.testing.assert_allclose(
                raw[key], row, atol=4 if key.startswith("t") else 0, rtol=0
            )
        a, c = d.panels(raw)
    _, arms = d.t.preparation()
    letter = np.sort(arms[order], axis=2)
    for j, r in [(0, a), (3, c)]:
        inferred = np.array(d.PAIRS)[r["code"]]
        if j == 3:
            inferred = 4 - inferred[:, :, ::-1]
        np.testing.assert_array_equal(inferred, letter)
        assert abs(r["launch"] - d.t.RATES[j] * start - d.t.SHIFTS[j]).max() < d.TIME


def test_names_under_changed_gains_and_clock_origins():
    # Two equal distances do not spoil the quartic coefficient test.
    gen = np.random.default_rng(5326)
    h = gen.uniform(-0.4, 0.4, 64)
    a = gen.uniform(0, 4, 64)
    b = np.r_[a[:12], gen.uniform(0, 6, 52)]
    lag = (np.array(d.t.TIMES) - h[:, None]) ** 2
    for gain in (23, 35, 51):
        product = gain / (np.sqrt(lag - a[:, None]) * np.sqrt(lag - b[:, None]))
        response = product + gen.uniform(-d.TOL, d.TOL, product.shape)
        origin, s, e, q = d.quartic(response)
        assert abs(origin - h).max() <= e
        assert abs(s - (a + b)).max() <= q


def test_controls():
    with np.load(d.t.FILE, allow_pickle=False) as file:
        a, c = d.panels(file)
        wrong = file["earlier0"].copy()
        wrong[0, 0] = ~wrong[0, 0]
        with pytest.raises(ValueError, match="Earlier prediction"):
            d.fit_early(a, wrong)
    c["code"][3, 0] = (c["code"][3, 0] + 1) % 10
    with pytest.raises(ValueError, match="Unmatched"):
        d.match(a, c)
    # Co-located elementary apertures and repeated sums are unresolved.
    with pytest.raises(ValueError, match="Ten signatures"):
        d.assign((d.DESIGN @ np.arange(5))[:, None])
