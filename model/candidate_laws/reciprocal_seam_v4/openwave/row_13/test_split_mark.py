"""Exact minors on recorded controls. No spectral solve in this test."""

from fractions import Fraction as F
from hashlib import sha256
import json
from pathlib import Path

import numpy as np

from . import split_mark as m


def test_rate_differences():
    d = json.loads(Path(m.__file__).with_suffix(".json").read_bytes())
    raw = Path(m.a.__file__).with_suffix(".json").read_bytes()
    assert d["cuts_sha256"] == sha256(raw).hexdigest()
    assert all(d[k] == v for k, v in m.s.wiring(False).items())
    assert d["unit"] == 10**9
    unit = d["unit"]
    e = 2 * F(2, 10**5) * (4 + 9 * F(11, 7)) + F(9, unit)
    assert 4 * e < F(3, 1000)
    for side, margin in [("N", 468), ("P", 392)]:
        assert len(d[side]) == 4
        for offset, reports in enumerate(d[side]):
            assert len(reports) == 4
            totals = [0] * 8
            for visit, rows in enumerate(reports):
                assert len(rows) == 1 + len(d["layers"][(offset + visit) % 4])
                for k, row in enumerate(rows):
                    assert (
                        len(row) == 8
                        and min(row) >= 0
                        and max(row) <= unit * (3 if k == 0 else 1)
                    )
                    if visit == k == 0:
                        assert row[:4] == row[4:]
                    scale = unit if k == 0 else 1570796327
                    for i, v in enumerate(row):
                        totals[i] += v * scale
            a, b, x, y = [totals[i + 4] - totals[i] for i in range(4)]
            lo = margin * 10**15
            assert min(a, b) > lo
            assert 4 * (a - lo) * (b - lo) > (2 * x - a - b) ** 2 + (2 * y - a - b) ** 2


def test_mark_on_already_split_control():
    # Leftmost occupied member a lower. Prepare two distinct colour amplitudes.
    layout = m.c.layouts()
    pos = np.flatnonzero(layout[0][:, 0] == 5)[0]
    cols = np.zeros((len(layout[0]), 5, 2), complex)
    cols[pos, :2] = np.eye(2)
    first = m.compare(*m.c.lift(cols.reshape(-1, 2)))[0]
    for visit in first:
        for row in visit:
            assert row[:4] == row[4:]


def test_single_end_contact():
    d = json.loads(Path(m.__file__).with_suffix(".json").read_bytes())
    assert d["holders"][-2:] == [1557806850, 1557806862]
    for side, limit in [("N", 120), ("P", 138)]:
        for offset, reports in enumerate(d[side]):
            (k,) = (i for i, row in enumerate(d["layers"]) if 8 in row)
            r = reports[(k - offset) % 4][1 + d["layers"][k].index(8)]
            a, b, x, y = [r[j + 4] - r[j] for j in range(4)]
            lo = limit * 10**6 + 4 * 2 * 20000
            assert min(a, b) > lo
            assert 4 * (a - lo) * (b - lo) > (2 * x - a - b) ** 2 + (2 * y - a - b) ** 2
