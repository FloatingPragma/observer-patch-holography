"""Re-read the extractions and exercise the aperture's controls on known inputs."""

import json
import numpy as np
import pytest
from scipy.stats import ncx2

from ...chime import sphere
from ...unison_loom import connection, reader
from ..passage import audit
from . import read, archive


def _same(actual, expected):
    if isinstance(expected, dict):
        assert actual.keys() == expected.keys()
        for k in actual:
            _same(actual[k], expected[k])
    elif isinstance(expected, list):
        for x, y in zip(actual, expected, strict=True):
            _same(x, y)
    elif isinstance(expected, float):
        assert actual == pytest.approx(expected, abs=1.0e-8, rel=1.0e-9)
    else:
        assert actual == expected


def test_reread():
    report = read.report()
    _same(report, json.loads((read.HERE / "results.json").read_bytes()))
    assert [s["paths"] for s in report["panels"].values()] == [127, 217]
    for group in list(report["panels"].values()) + list(report["starts"].values()):
        e = group["electric"]
        assert e["marked"]["above_zero"] and group["loops"]["marked"]["above_zero"]
        assert not any(obj["flag"] for obj in group["blank"].values())
        for k in ("cost", "chi2", "rank"):
            assert e["transverse"][k] == pytest.approx(e["marked"][k] + e["rest"][k])
        for row in e.values():
            lo, hi = row["interval"]
            df = row["rank"]
            if lo > 0:
                assert ncx2.sf(row["chi2"], df, 4 * lo) == pytest.approx(
                    read.TAIL, abs=1.0e-12
                )
            assert ncx2.cdf(row["chi2"], df, 4 * hi) == pytest.approx(
                read.TAIL, abs=1.0e-12
            )
    for group in report["panels"].values():
        pair = group["comparison"]
        assert not (pair["electric_larger"] or pair["electric_smaller"])
        assert abs(pair["loop_z"]) < 5


def test_independent_positions():
    info, tape, _ = archive.receive("L3-1563001")
    rows = read.passage.select(info, tape["lab"])
    selected = read.aperture(info, rows)
    np.testing.assert_array_equal(read.aperture(info, rows + rows[::-1]), selected)
    sites = [r["origin"] for r in rows]
    faces = np.array(info["faces"])
    ends = connection.Mesh(info).ends
    codes = sphere._codes(info).reshape(len(faces), -1, 3)
    for t, lab in enumerate(tape["lab"]):
        paths, _, _ = audit._paths(ends, lab, codes[:, t].astype(int))
        corners = set()
        for i, row in enumerate(rows):
            if row["t"] <= t:
                continue
            corners.update(faces[sites[i]])
            contacts, sites[i], live = paths[sites[i]]
            for _, _, j, _, swap in contacts:
                if swap:
                    corners.update(faces[j])
            if not live:
                assert sites[i] == row["j"]
        assert sorted(corners) == np.flatnonzero(selected[t]).tolist()


def test_projection_controls():
    info, tape, _ = archive.receive("L2-1562001")
    edges = connection.Mesh(info).ends
    c = read.rings(info)
    row = read.passage.select(info, tape["lab"])[0]
    mask = read.aperture(info, [row])[1]
    ring = c[:, np.flatnonzero(mask)[0]]
    g = np.cos(np.arange(len(info["faces"])))
    gradient = g[edges[:, 0]] - g[edges[:, 1]]
    y = (tape["lo"][1] + tape["hi"][1]) / 2

    def norm(a):
        return read.components(c, mask, a)[1]

    reference = norm(y)
    assert norm(-y) == pytest.approx(reference)
    assert norm(y + gradient) == pytest.approx(reference)
    assert norm(gradient) < 1.0e-20
    assert norm(gradient + ring) == pytest.approx(ring @ ring)
    # Reverse half the library's loop conventions.
    c[:, ::2] *= -1
    assert norm(y) == pytest.approx(reference)
    full = np.ones(c.shape[1], bool)
    rank, all_power, _ = read.components(c, full, y)
    assert rank == c.shape[1] - 1
    assert all_power >= reference
    assert read.components(c, ~full, y) == (0, 0.0, 0.0)


def test_calibration_controls():
    info, tape, real = archive.receive("L2-1562001")
    mesh = reader.layout(info)
    theta = (tape["lo"][0] - tape["hi"][0]) * np.sqrt(reader.S) / 2
    link = reader.pulses(read.ports.H[mesh.port], theta)
    tr, _ = reader.loops_and_gradient(mesh, link)
    np.testing.assert_allclose(
        read.opening(info, tape), tr[:, [0, 2]], atol=1.0e-10, rtol=0
    )
    reference = read.sample(info, tape, real)
    # Calibration controls only. Neither altered input is a new history.
    altered = real.copy()
    altered[0] += 3
    wrong = read.sample(info, tape, altered)
    assert read.blank_test(*wrong["blank"]["loops"])["flag"]
    assert wrong["loops"] == reference["loops"]
    modified = {k: v.copy() for k, v in tape.items()}
    v = read.rings(info)[
        :,
        np.flatnonzero(read.aperture(info, read.passage.select(info, tape["lab"]))[1])[
            0
        ],
    ]
    for name in ("lo", "hi"):
        modified[name][0] += 20 * v
    wrong = read.sample(info, modified, real)
    assert read.blank_test(*wrong["blank"]["electric"])["flag"]
    assert wrong["electric"] == reference["electric"]
