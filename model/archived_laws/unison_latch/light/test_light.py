"""Outputs of 8's local meter, its alternative decoders and the frozen repeat."""

import json
from math import acos, pi, sqrt, sin
import numpy as np
import pytest
from . import read, expansion, acquire
from .replica import read as repeat, acquire as other


def test_receiver():
    data = read.report()
    saved = json.loads((read.HERE / "read.json").read_bytes())
    assert data["receipts"] == saved["receipts"]
    assert data["settlements"] == 61 and data["writes"] == 1403
    assert len(data["local"]) == 58
    assert all(v["origin_write"] == v["predicted"] for v in data["local"])
    assert min(v["absolute_shift"] for v in data["local"]) > 1e-8
    assert data["per_tolerance"] == saved["per_tolerance"]
    assert [r["wrong_all"] for r in data["per_tolerance"]] == [0, 0, 42]
    assert all(r["wrong8"] == 0 for r in data["per_tolerance"])
    assert data["surface"]["wrong_all"] == data["shared_ring"]["wrong_all"] == 0
    assert data["roll_source"]["wrong_all"] == 916
    assert data["tangent_singular_values"][-1] > 3
    np.testing.assert_allclose(data["tangent_gram"], saved["tangent_gram"], atol=1e-10)


def test_cycle_and_replication():
    saved = json.loads((other.HERE / "read.json").read_bytes())
    for a, b in zip((acquire, other), saved, strict=True):
        v = repeat.score(a)
        assert v == b
        assert not v["changed"]
        for s in v["summary"]:
            assert s["early"] == 24 and s["late"] == 12
        assert v["summary"][0]["errors_of_348"] == 0
        # Compute each crossing from the six raw close traces without
        # using a direction, a graph, a source strength or a propagation speed.
        (_, _, (_, ref, _)), *arms = a.load()
        for (edge, _), _, (_, u, _) in arms:
            if edge in repeat.CYCLE:
                seq = repeat.CYCLE
                j = seq.index(edge)
                for step in (-1, 1):
                    b = seq[(j + step) % 6]
                    assert abs(u["close"][0, b] - ref["close"][0, b]) > 1e-8
                b = seq[(j + 3) % 6]
                assert np.max(abs(u["close"][:2, b] - ref["close"][:2, b])) < 1e-12
                assert abs(u["close"][2, b] - ref["close"][2, b]) > 1e-10


def test_chart_and_alternatives():
    values = expansion.report()
    for key, n in (("at8", 58), ("primary", 1740), ("repeat", 348)):
        v = values[key]
        assert v["count"] == n
        lo, hi = v["static_interval"]
        assert lo < read.SPEED < hi
        assert all(r["errors"] == 0 for r in v["curved_examples"])
    assert values["flat_radius_lower"] > 1
    info = next(acquire.load())[2][0]
    n, _ = read.placement(info)
    angles, xyz = read.polar(n, read.RHO)
    for e in (2, 19):
        assert acos(n[23] @ n[e]) == pytest.approx({2: pi / 3, 19: 4 * pi / 5}[e])
        assert np.linalg.norm(xyz[e]) * read.SPEED == pytest.approx(angles[23, e])
        assert 2 * read.RHO * sin(acos(n[23] @ n[e]) / 2) == pytest.approx(
            sqrt(2 - 2 * np.cos(angles[23, e]))
        )
    # The local logarithm map actually recovers all pair distances.
    norm = np.linalg.norm(xyz, axis=1) * read.SPEED
    p = np.column_stack((np.sinc(norm / pi)[:, None] * read.SPEED * xyz, np.cos(norm)))
    np.testing.assert_allclose(p @ p.T, np.cos(angles), atol=1e-12)


def test_one_delivery_with_all_targets_and_excluded_data_hidden():
    from . import ordinary as single

    values = single.report()
    assert values["openings"] == 32 and len(values["records"]) == 140
    assert values["scores"]["chart"]["max_abs"] < 1e-12
    assert values["scores"]["inner"]["hits"] == values["scores"]["alone"]["hits"] == 0
    records = json.loads(single.OUTPUT.read_text())
    for key in ("observed", "chart", "inner", "alone"):
        np.testing.assert_allclose(
            [r[key] for r in values["records"]],
            [r[key] for r in records["records"]],
            rtol=0,
            atol=1e-10,
        )
    for arm, _, (i, t, h) in single.acquire.load("fit"):
        if arm[-2:] != (acquire.SEED, None):
            continue
        visible = {k: t[k] for k in ("lo", "hi", "lab")}
        m, bins, opening, gains, here = single.inputs(i, visible, read.RHO)
        assert len(h) == 23
        for w in range(1, 24):
            first = opening.copy()
            first[:, bins > w] = np.nan
            f = gains.astype(float)
            f[np.arange(len(h))[:, None] + bins[None, :] >= w] = np.nan
            own = here.copy()
            own[np.arange(len(h)) != w - 1, :] = np.nan
            p = single.predict(m, bins, first, f, own, w, "chart")
            assert abs(p - t["close"][w - 1, 23]) < 1e-9
        break
    else:
        raise AssertionError("ordinary run absent")
