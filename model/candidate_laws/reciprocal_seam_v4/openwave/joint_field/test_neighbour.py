"""Check the independent contact, complete field and coasting comparisons."""

import json
from pathlib import Path
from fractions import Fraction

import numpy as np
import pytest

from . import neighbour as n

HERE = Path(__file__).parent


@pytest.fixture(scope="module")
def fixture():
    doc = json.loads((HERE / "neighbour.json").read_bytes())
    c, link, e, src = n.sphere_input.build(False)
    assert src == doc["source"]
    a = c.index[link]
    geom, wave = n.sf.coordinates(c, a)
    f, d, coefficient = n.pulse(c, link)
    assert f == 37 == doc["drive_face"] and coefficient == Fraction(
        doc["coefficient"]
    ) == Fraction(1, 9)
    assert doc["loop"] == [[*c.seams[i], int(d[i])] for i in np.flatnonzero(d)]
    return doc, c, e, a, d, geom, wave


def test_circulation_and_price(fixture):
    doc, c, e, a, d, geom, wave = fixture
    # Compute overlaps from the individual incident faces.
    assert {u for edge in doc["loop"] for u in edge[:2]}.isdisjoint(c.seams[a])
    assert np.array_equal(geom["curl"][:, 37], d)
    assert [int(geom["curl"][:, i] @ d) for i in [40, 41]] == [0, -1]
    B = geom["curl"] / np.sqrt(geom["area"]) / 3
    assert abs(doc["variance"] - wave[0] @ wave[0].conj()) < 1e-11
    assert doc["exchange_norm"] == np.pi / 2
    cells = json.loads((HERE / "sphere_field.json").read_bytes())
    for v, row in zip(doc["arms"], cells["arms"], strict=True):
        assert v["name"] == row["arm"]
        assert abs(v["terminal"] - row["readings"][1]["tip"]) < 1e-11
        assert abs(v["initial"] - row["readings"][0]["tip"]) < 1e-11
        for t, item in zip([0, 0.5, 1], v["settings"], strict=True):
            comp = n.response(
                B, a, e, d, t, v["initial"], v["terminal"], v["integrated"]
            )
            for k, value in item.items():
                assert abs(comp[k] - value) < 1e-12
            assert abs(item["terminal_link_odd"] - (t - 1) / 9) < 1e-12
        assert (
            abs(v["settings"][1]["work_odd"] + (v["terminal"] - v["initial"]) / 648)
            < 1e-13
        )
    assert doc["half_per_transfer"] == -1 / 648
    assert doc["arms"][0]["settings"][2]["work_odd"] < -0.00056
    assert all(
        abs(rec["work_odd"]) < 1e-12
        for arm in doc["arms"][-2:]
        for rec in arm["settings"]
    )


def test_means_only(fixture):
    doc, c, e, a, d, geom, wave = fixture
    # Larger oscillator space, no two-word propagator or residence formula.
    fresh = n.electric_export(geom, wave, e, d, cap=9)
    raw = doc["electric"]
    values = np.array(raw["displaced_prices"])
    assert values.shape == (2, 3, 2, 6)
    assert np.max(abs(values - fresh["displaced_prices"])) <= 1
    cost = (values[1] - values[0]) * raw["unit"]
    assert np.max(abs(cost[:, :, 5])) < 2e-10
    assert np.min(cost[:, :, 4]) > 0.00080
    predicted = np.array(
        [[rec["work_odd"] for rec in arm["settings"]] for arm in doc["arms"]]
    )
    np.testing.assert_allclose(
        (cost[:, 1] - cost[:, 0]).T / 2, predicted, atol=2e-10, rtol=0
    )
    assert raw["cutoff"] == 6 and raw["unit"] == 1e-10
    assert raw["seams"] == fresh["seams"] and len(raw["seams"]) == 11
    np.testing.assert_allclose(raw["weight"], fresh["weight"], rtol=0, atol=1e-13)
    assert abs(np.abs(raw["weight"]).sum() - 4 / 3) < 1e-14
    assert np.max(abs(np.array(raw["stops"]) - fresh["stops"])) <= 1
    for (delta, avg), v in zip(n.infer(raw, a), doc["arms"], strict=True):
        assert abs(delta + v["initial"] - v["terminal"]) < 1e-9
        assert abs(avg + v["initial"] - v["integrated"]) < 1e-9
        for t, item in zip([0, 0.5, 1], v["settings"], strict=True):
            work = -((1 - t) * delta + (2 * t - 1) * avg) / 324
            assert abs(work - item["work_odd"]) < 1e-11


def test_unequal_inputs_and_null():
    # Random pre-shear readings, including unrelated fluxes. Only the
    # shift of the copies is stipulated, not a displacement model for the source.
    rng = np.random.default_rng(818)
    for live in (False, True):
        for _ in range(12):
            b = rng.normal(size=(10, 5)) * 0.1
            if not live:
                b[0] = 0
            x = rng.normal(size=10)
            z = rng.uniform(-3, 3)
            y = x.copy()
            y[0] += z
            p, q = rng.normal(size=(2, 5))
            d = b @ rng.normal(size=5)
            if live:
                d = d - (b @ b[0]) * d[0] / (b[0] @ b[0])
            w = b.T @ d

            def price(t):
                end = q - t * w / 2
                return n.cost(y + t * d + b @ end, end, b) - n.cost(
                    x + t * d, p + t * w / 2, b
                )

            for amp in (1, -4, 2300):
                predicted = -z * amp * (b[0] @ w) / 216
                assert abs((price(amp) - price(-amp)) / 2 - predicted) < 1e-10
                assert live or predicted == 0
