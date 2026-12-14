"""A finite regional entropy test with unknown launch correlations."""

from fractions import Fraction as F
from hashlib import sha256
import json
from pathlib import Path

import numpy as np

from . import compact_action as m

OUT = Path(__file__).with_suffix(".json")
UNIT = 10**6
VAR = 1000
TARGET = 30
CUT = -5


def select(excess):
    # Comparator chosen by the excess mean square of face 7 at count two.
    return 8 if 81 * excess <= F(2 * (VAR + CUT), UNIT) else 13


def read():
    raw = m.OUT.read_bytes()
    d = json.loads(raw)
    source, g, *_ = m.f.cm.chart_data()
    assert source == d["source"]
    curl = g["curl"]
    areas = np.rint(g["area"] * 6).astype(np.int64)
    lap = (curl.T @ curl).astype(np.int64)
    ids = np.array(d["faces"][-1])
    X, Y = m.recover(lap, areas, ids)
    amps = curl[m.f.SEAMS].T.astype(int) @ np.array(m.POWERS).T
    assert set(np.flatnonzero(amps.any(axis=1))) <= set(d["faces"][0])
    assert m.GRID % UNIT == 0
    rows = []
    for faces, q in zip(d["faces"][::2], [TARGET, -TARGET], strict=True):
        idx = np.searchsorted(ids, faces)
        assert idx[0] == 0 and ids[idx].tolist() == faces
        j = idx[1:] - 1
        cols = amps[faces].astype(object)
        cov = np.array([[VAR, q], [q, VAR]], dtype=object)
        assert VAR > abs(q)
        shift = cols[:, :2] @ cov @ cols[:, :2].T
        new_y = Y[np.ix_(idx, idx)] + shift * (m.GRID // UNIT)
        row = m.interval(X[np.ix_(j, j)], new_y, cols)
        cross = F(row[2] - row[3], 2 * UNIT)
        assert cross * q > 0
        lower = abs(cross) - F(110, UNIT)
        # Absolute excess square tolerance, including blank and calibration.
        dq = F(81, 2) * F(4, 10**8)
        assert dq < F(2, UNIT)
        ideal = lower * F(abs(q - CUT), UNIT)
        gain = lower * F(abs(q - CUT) - 2, UNIT)
        assert ideal > F(462, 10**9)
        assert gain > F(425, 10**9)
        rows.append(
            dict(
                faces=faces,
                covariance_millionths=q,
                costs_millionths=row,
                slope=float(cross),
                ideal_nats=float(ideal),
                guaranteed_nats=float(gain),
            )
        )
    return dict(
        source=source,
        compact_action_sha256=sha256(raw).hexdigest(),
        variance_millionths=VAR,
        cut_millionths=CUT,
        face7_square_tolerance=4e-8,
        controls=rows,
        measured_proper_volume=None,
        measured_area=None,
    )


if __name__ == "__main__":
    print(json.dumps(read(), indent=2, allow_nan=False))
