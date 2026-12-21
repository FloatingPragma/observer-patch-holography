"""Single-history transfer replay, including a detector with masked inputs."""

import json
import numpy as np

from . import every


def test_receipts_cover_every_close():
    data = json.loads(every.OUTPUT.read_text())
    rows = [r for group in data.values() for r in group.values() if r["writes"]]
    assert len(rows) == 42
    assert sum(r["native"]["tested"] for r in rows) == 125280
    assert sum(r["taylor"]["hits"] for r in rows) == 115729
    assert sum(r["masked"]["hits"] for r in rows) == 579
    for r in rows:
        assert r["native"]["hits"] == r["native"]["tested"]
        assert r["native"]["homes"] == r["native"]["homes_exact"]
        assert r["parallel_difference"] == 0
        assert r["native"]["max_error"] < 2e-14
        assert len(r["predictions"]) == r["writes"]


def test_late_numerics_without_inadmissible_readings(archive_arithmetic):
    seed, (info, t, _) = next(every.cone.controls("holdout"))
    assert seed == 202612911
    data = every.cone.inputs(info, t)
    m = every.connection.Mesh(info)
    bins = every.cone.geometry(info)["cone"][:, data.target]
    expected = json.loads(every.OUTPUT.read_text())["holdout"][str(seed)]
    for w in [2, 55, len(data.gains)]:
        # Poison inadmissible readings and bypass the prefix cache.
        opening = np.where(bins[None, :] <= w, data.opening, np.nan)
        gains = np.where(
            bins[None, :] + np.arange(1, len(data.gains) + 1)[:, None] <= w,
            data.gains,
            np.nan,
        )
        local = np.full_like(data.local, np.nan)
        local[w - 1] = data.local[w - 1]
        masked = data._replace(opening=opening, gains=gains, local=local)
        value = every.restricted(masked, m, bins, w)
        assert np.isfinite(value)
        assert abs(value - expected["predictions"][w - 1]) < 1e-9
        assert abs(value - t["close"][w - 1, data.target]) < 1e-9
