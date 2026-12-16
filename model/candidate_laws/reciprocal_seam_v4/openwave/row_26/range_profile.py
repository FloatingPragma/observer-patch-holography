"""Matched steady exchange from pooled colour scores on the 1235 visitor."""

import json
from math import sqrt
from pathlib import Path

import numpy as np

from . import charge_profile as cp, colour_range as cr

OUT = Path(__file__).with_suffix(".json")
# (reference holder, continuing write), last one reserved.
PANEL = ((4, 4), (3, 6), (4, 6), (3, 5))


def squares(s):
    return [[s, 1, 0, 1, s, 1 + 2 * s, 1], [1 + 2 * s, s, 1, 0, 1, s, s]]


def pooled(effects, sheet):
    """Average the sign over every terminal site before taking angle contrasts."""
    _, frames = cr.frames(sheet)
    signs = cr.readings(frames)
    rows = []
    for home, t in PANEL:
        raw = np.einsum("kt,kij->tij", signs[home - 3], effects[t - 1])
        rows.append(-9 / 16 * np.einsum("t,tij->ij", cr.angles(), raw))
    return np.stack(rows)


def report():
    sheet = cp.guide.registration()["1235"]
    effects = list(cp.stops(sheet))
    table = np.array(squares(2 + 2 / sqrt(5)))
    cols = cp.directions()
    calibration = np.stack(
        [table[i - 3] @ cp.responses(effects[t - 1])[:, :3] for i, t in PANEL]
    )
    inv = np.linalg.inv(calibration[:3])
    decoder = np.vstack(
        [inv[0], inv[1] / 2, 2 * (inv[0] + inv[1]), calibration[3] @ inv]
    )
    system = np.vstack([calibration[1:3], [1, 1, 0]])
    lottery = np.linalg.solve(system, [0, 0, 1])
    lottery /= sum(lottery)
    assert np.min(lottery) > 0
    mixed = np.einsum("k,kij->ij", lottery, cols[:3])
    operators = pooled(effects, sheet)
    records = {}
    for key, d in zip(("F", "R", "V0", "U", "lottery"), [*cols, mixed], strict=True):
        change = d / (20 if key == "U" else 2048)
        values = np.einsum("kij,ji->k", operators, change).real
        actual = np.array(
            [np.vdot(op, change).real for op in (cp.cb.P[2], cp.cb.P[1], cp.cb.Q)]
        )
        predicted = decoder @ values[:3]
        np.testing.assert_allclose(predicted, [*actual, values[3]], atol=5e-13, rtol=0)
        records[key] = dict(
            panel=values.tolist(), neutral=actual.tolist(), decoded=predicted.tolist()
        )
    return dict(
        manifest=json.loads(cp.guide.guide.OUT.read_bytes())["manifest"],
        names=[*sheet[0], sheet[1][3, 0][0]],
        panel=[list(k) for k in PANEL],
        weights_F_R_V0=lottery.tolist(),
        decoder_c_b_Q_hold=decoder.tolist(),
        gains=np.abs(decoder).sum(axis=1).tolist(),
        records=records,
    )


if __name__ == "__main__":
    OUT.write_text(json.dumps(report(), indent=2) + "\n")
