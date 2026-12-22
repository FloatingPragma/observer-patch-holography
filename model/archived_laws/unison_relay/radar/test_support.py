"""End-to-end bearing readout and independent checks on the optical bounds."""

import json
from math import cosh, sqrt
from pathlib import Path

import numpy as np
import pytest

from ...unison.round_screen import geometry
from ..echo.test_echo import compare
from . import support


@pytest.fixture(scope="module")
def result():
    value = support.report()
    compare(value, json.loads(Path(__file__).with_name("support.json").read_bytes()))
    return value


def test_deliveries_and_lags(result):
    assert result["source"]["settlements"] == 304
    assert result["source"]["seals"] == 6080
    assert result["reciprocal_residual"] < 1e-12
    assert (result["both_directions"], result["eligible_pairs"]) == (240, 276)
    rows = result["classes"]
    assert [r["first_write"] for r in rows] == [1, 2, 2, 3, None, 3, 3, 4, 4]
    assert sum(r["directed"] for r in rows) == 24 * 30
    assert rows[4]["example"] == [0, 18]
    assert rows[4]["peak_held"] < 1e-12
    assert rows[-1]["example"] == [0, 9]
    assert rows[-1]["first_half"] == pytest.approx(0.009446738611)


def test_patch_extrema(result):
    # An independent search of all corners and edge midpoints. These points
    # attain every analytic lower bound for these L0 supports.
    _, (info, _, _) = next(support.runs.load())
    f = np.asarray(info["faces"])
    v = geometry.chart(f).xyz

    def samples(homes, seam):
        a, b = homes
        patches = [sorted(set(f[a]) & set(f[b]))] if seam else [f[a], f[b]]
        raw = []
        for patch in patches:
            x = v[patch]
            raw.extend(x)
            raw.extend(x + np.roll(x, 1, axis=0))
        return np.array(raw) / np.linalg.norm(raw, axis=1)[:, None]

    for row in result["classes"]:
        a, b = (support.runs.PAIRS[j] for j in row["example"])
        for name in ("seam", "union"):
            x, y = (samples(h, name == "seam") for h in (a, b))
            chord = np.linalg.norm(x[:, None] - y, axis=2).min()
            assert chord == pytest.approx(row["chords"][name], abs=1e-10)


def test_budget_and_density(result):
    arms = result["pairwise"]
    assert [arms[k]["conflicts"] for k in ("midpoint", "seam", "union")] == [
        198,
        126,
        0,
    ]
    u = result["speed"]
    bound = result["fixed_edge_5"]
    assert arms["union"]["speed_floor"] < u < bound["speed_floor"]
    assert arms["seam"]["one_period_earlier_floor"] < u < arms["seam"]["speed_floor"]
    assert bound["one_period_earlier_floor"] < u
    assert bound["radial_nec"] == pytest.approx(1 - (u / 0.4) ** 2)
    # Hyperbolic cosine rule for both measured legs at one compactness.
    h2 = (1 - bound["monotone"]) / bound["monotone"]
    total = sum(2 * h2 * (cosh(k * u / sqrt(h2)) - 1) for k in [3, 4])
    assert total == pytest.approx(4, abs=1e-9)


def test_certificate_requires_reverse_signals(result):
    # Restore onset using the archived classes and a separate address chart.
    _, (info, _, _) = next(support.runs.load())
    f = np.asarray(info["faces"])
    v = geometry.chart(f).xyz
    q = np.array(
        [v[sorted(set(f[a]) & set(f[b]))].sum(0) for a, b in support.runs.PAIRS]
    )
    q /= np.linalg.norm(q, axis=1)[:, None]
    chords = np.linalg.norm(q[support.EDGES, None] - q, axis=2)
    onset = np.zeros_like(chords, dtype=int)
    for row in result["classes"]:
        onset[np.isclose(chords, row["chords"]["midpoint"])] = row["first_write"] or 0
    g = v @ v.T
    g[np.isclose(abs(g), support.C)] = (
        np.sign(g[np.isclose(abs(g), support.C)]) * support.C
    )
    assert support.certificate(f, g, onset) == result["fixed_edge_5"]["witness"]
    onset[support.EDGES.index(10), 5] = 0
    with pytest.raises(ValueError, match="missing reciprocal"):
        support.certificate(f, g, onset)


def test_sensitivity(result):
    s = result["sensitivity"]
    assert s["midpoint"]["hits"] == 155
    assert s["midpoint"]["chance_tail"] < 0.001
    assert s["seam"]["hits"] == 132
    assert s["seam"]["chance_tail"] > 0.1
    assert s["held_except_source"]["hits"] == 249
