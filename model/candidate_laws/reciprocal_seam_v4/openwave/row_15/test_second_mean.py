"""Independent price, crossing, and numerical error checks."""

import json
from pathlib import Path

import numpy as np

from ...runner import check
from ..row_13 import phase_witness as pw
from . import second_mean as m

HERE = Path(m.__file__).parent


def receipt():
    return json.loads((HERE / "second_mean.json").read_text())


def test_replay_and_missing_component():
    data = receipt()
    check(m.read(), data)
    d = data["omitted"]
    assert d["rms"] > 0.0545
    norms = [np.linalg.norm(x["residual"]) - 4e-6 for x in d["sectors"]]
    assert np.array([1 / 3, 1 / 2, 1 / 6]) @ np.square(norms) > 0.501 * 0.0544**2


def test_ordering():
    data = receipt()
    assert np.array_equal(
        np.rint(1e10 * np.array(data["centered"])), [7649555, 8630153]
    )
    first = json.loads(pw.SOURCE.read_bytes())
    a, b = pw.calibrated(first["sweep_ports"])

    # Re(i u conjugate(c2)) = Im(c2) Re(u) - Re(c2) Im(u).
    def weighted(block):
        return 8630153 * block[2] - 7649555 * block[3]

    x, y = weighted(a), weighted(b)
    s = 2 * pw.UNIT * 10**10 // 10**9
    for sl, sign, n in [(slice(3), 1, 8735), (slice(3, 6), -1, 5197)]:
        h = pw.hermitian(x[sl, sl], y[sl, sl])
        pw.positive(sign * (h - n * s * np.eye(6, dtype=np.int64)))
    assert 8735 - 5197 - 2 * 16 > 3500
    # The in-phase control has overlapping ranges.
    t = data["comparison"]
    assert t["aligned_N"][0] < t["aligned_P"][1]
    assert t["aligned_N"][1] > t["aligned_P"][0]


def test_split_routes():
    data, spaces, ids = m.r.e.m.sector(12)
    floor = m.r.e.setup(data, spaces, ids)[3]
    w = data[0][floor]
    assert ["".join(map(str, w[j])) for j in (1, 3)] == ["115140015114", "115140041511"]
    prior = json.loads((HERE / "local_mean.json").read_text())
    order = sum(prior["layers"], [])
    times = [order.index(j) for j in range(7, 11)]
    assert times != sorted(times) and times != sorted(times, reverse=True)
    t = receipt()["comparison"]["split_signs"]
    assert t[0] - t[1] > 8.99e-6


def test_derivative_on_varied_layouts():
    chart, q, _, _ = m.r.layouts()
    q = q[::413]
    paths = m.paths(chart, q)
    h = 1e-5
    t, d = m.traces(paths, len(q)).T
    plus = m.traces(paths, len(q), 1 + h)[:, 0]
    minus = m.traces(paths, len(q), 1 - h)[:, 0]
    np.testing.assert_allclose(d, 1j * (plus - minus) / (4 * h), rtol=0, atol=1e-8)
    base = m.m.double_return(chart, q)[0].mean()
    assert abs(np.array([1 / 3, 1 / 2, 1 / 6]) @ t - base) < 1e-13
