"""Check source identity, the unused channel, the charge-preserving alternative and controls."""

import json

import numpy as np
import pytest

from ....unison_reply import front
from ...echo.test_echo import compare
from ..carrier.follow import returns
from . import read


def saved():
    return json.loads((read.HERE / "read.json").read_bytes())


def test_receipts():
    r = read.report()
    compare(r, saved())
    assert len(r["cases"]) == 384
    for group, selected, continued, later in (
        ("any", 341, 192, 871),
        ("one_away", 261, 90, 433),
        ("both_away", 244, 72, 355),
        ("one_back", 100, 20, 109),
        ("both_back", 22, 5, 24),
    ):
        g = r["summary"][group]
        assert [g["selected"], g["continuing"], g["later"]] == [
            selected,
            continued,
            later,
        ]
    both = r["summary"]["both_away"]
    assert (both["local_starts"], both["local_ring_writes"]) == (65, 790)
    assert 56.91 < both["sums"]["off_homes"][0] < 56.92
    assert 12.65 < both["sums"]["local14"][0] < 12.66
    assert r["summary"]["both_back"]["sums"]["local14"][0] < 0


def test_charge_preserving_alternative_and_separation():
    cases = saved()["cases"]
    for panel in read.PANELS:
        for key, (i, t, _) in panel.load():
            if not cases[key]:
                continue
            mesh = read.reader.layout(i)
            d, p = read.longitudinal(mesh)
            np.testing.assert_allclose(d @ p, d, rtol=0, atol=1e-12)
            np.testing.assert_allclose(p @ p, p, rtol=0, atol=1e-12)
            np.testing.assert_allclose(p, p.T, rtol=0, atol=1e-12)
            np.testing.assert_allclose(np.diag(p), 19 / 30, rtol=0, atol=1e-12)
            z = (t["lo"][0] - t["hi"][0]) / np.sqrt(12)
            f = front._gains(mesh, front._words(i), t["lab"])
            ring_edges = {
                int(c): set(edges)
                for cs, ids, _ in mesh.rings
                for c, edges in zip(cs, ids, strict=True)
            }
            for event in cases[key]:
                e = event["edge"]
                assert event["homes"] == mesh.pair[e].tolist()
                edge_free = [j for j in range(12) if e not in ring_edges[j]]
                free = [
                    j
                    for j in range(12)
                    if not set(mesh.pair[list(ring_edges[j])].ravel()).intersection(
                        event["homes"]
                    )
                ]
                assert edge_free == event["rings"]["off_edge"]
                assert free == event["rings"]["off_homes"]
                assert (
                    sorted(set(free).intersection(i["faces"][14]))
                    == event["rings"]["local14"]
                )
                omit = list(read.predictions(mesh, z, f, event))
                charge = list(read.predictions(mesh, z, f, event, p))
                np.testing.assert_allclose(omit, charge, atol=1e-9, rtol=0)
                if event["later"]:
                    np.testing.assert_array_equal(event["off_homes_by_lag"][0], [0] * 3)


def test_returning_vacancy_and_prefix():
    i, t, h = dict(read.circle_runs.load())["202612564"]
    (r,) = returns(i, t["lab"], h)
    assert r["start"] == 18 and r["load"] == 0
    assert r["closes"] == [17, 18, 9] and r["neutralization"] == [3, 18, 9]
    assert h[2, [9, 18]].tolist() == [-1, -1]
    (event,) = saved()["cases"]["202612564"]
    assert event["origins"] == [0, 18] and event["incoming"] == [2, 0]
    assert event["rings"]["local14"] == [3, 9]
    assert event["later"] == 8 and "both_away" in event["groups"]
    assert "one_back" in event["groups"] and "both_back" not in event["groups"]
    mesh = read.reader.layout(i)
    f = front._gains(mesh, front._words(i), t["lab"])
    z = (t["lo"][0] - t["hi"][0]) / np.sqrt(12)
    x = np.array(list(read.predictions(mesh, z, f, None)))
    alt = np.array(list(read.predictions(mesh, z, f, event)))
    for j in range(len(h)):
        cut = f.copy()
        cut[j:] = 0
        other = np.array(list(read.predictions(mesh, z, cut, None)))
        np.testing.assert_array_equal(x[: j + 1], other[: j + 1])
    # Sensor resolution and orientation check on the two computed means.
    right = sum(read.scores(y, y, q) for y, q in zip(x, alt, strict=True))
    wrong = sum(read.scores(q, y, q) for y, q in zip(x, alt, strict=True))
    assert right[:, 0].sum() == pytest.approx(6.78537559)
    np.testing.assert_allclose(wrong[:, 0], -right[:, 0], atol=1e-12)
    np.testing.assert_array_equal(right[:, 0], right[:, 1])
    assert np.max(abs(x[3] - alt[3])) > 0.1
    assert read.scores(x[3], x[3], alt[3])[:, 2].sum() == pytest.approx(0, abs=1e-12)
    assert (
        np.max(
            abs(
                np.linalg.norm(x[5, :, :2], axis=1)
                - np.linalg.norm(alt[5, :, :2], axis=1)
            )
        )
        > 0.01
    )
