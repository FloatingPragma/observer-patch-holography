"""Check coverage, rank margins and unconditional error bounds of the wider tests."""

import json
from pathlib import Path

import numpy as np

from . import extended_veto as x
from . import veto_ports

DATA = json.loads(Path(x.__file__).with_suffix(".json").read_bytes())


def test_readout_margins():
    assert DATA["rate"] == x.RATE == 0.0001
    assert DATA["cut"] == x.v.CUT
    assert [(p["width"], p["end"]) for p in DATA["trials"]] == [
        (36, 64),
        (60, 48),
        (64, 48),
    ]
    for panel in DATA["trials"]:
        width, end = panel["width"], panel["end"]
        # A fourth visit cannot be the first hit. Equal lags up to its
        # scalar are counted only once, including a release-time control.
        lags = [end - j for j in range(1, end + 1) if j % 4]
        keys = {lag - int(lag % 4 == 1) for lag in lags}
        assert len(lags) == len(keys)
        n = (len(keys) + 1) * width
        assert veto_ports.lower(x.RATE, x.RATE, 0, 1e-9, n) > 0.000069
        for s in panel["sides"]:
            assert s["split_columns"] == n
            assert s["kept"] > 0.00014 and s["discarded"] < 1e-12
            assert s["rank"] + 3 * (end // 4) < 2430
            assert s["matching_error"] + s["wrong_sum"] + s["split_sum"] < 1e-22
            assert s["higher_split"] > 1.7e-6
            assert s["minimum"] > 0.00035
            assert abs(s["norm"] ** 2 * s["minimum"] - x.RATE) < 1e-12
            assert s["norm"] < 0.54


def test_calendar_and_union():
    for k, v in x.v.e.m.route(12, False).items():
        assert DATA[k] == v
    data, spaces, ids = x.v.e.m.sector(12)
    w, _, _, cuts = data
    start, cost, _, low = x.v.e.setup(data, spaces, ids)
    charged = np.nonzero((w == 1) | (w == 5))[1].reshape(-1, 8)
    rows = np.flatnonzero((cost == 12) & (charged[:, 4] - charged[:, 3] > 1))
    full = set(x.floor.orbits(w, rows))
    base = {(int(i),) for i in np.flatnonzero(low)}
    extra = set(x.floor.additional(w, cuts))
    single = set(x.floor.orbits(w, x.floor.split_rows(w, cuts, 1)))
    new = full - base - extra - single
    assert list(map(len, (base, extra, single, new, full))) == [16, 20, 24, 4, 64]
    for group in full:
        assert not np.any(start[list(group)])
        assert np.isin(w[list(group), 5:7], [0, 4]).all()
    for (i,) in new:
        assert tuple(w[i, [0, 5, 6, 11]]) == (0, 4, 4, 0)
