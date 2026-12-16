"""One terminal charge event bounds the conserved exchange of a neutral launch."""

import json
from pathlib import Path

import numpy as np
from scipy.linalg import eigvalsh

from . import path_volume as pv

n = pv.n
OUT = Path(__file__).with_suffix(".json")
# Site order 1,2,3,4,5,6,X. Every terminal stop uses fresh copies.
SETTINGS = {
    12: ((0, 0, 1, 0, 1, 0, 0), 0.00098, 0.096),
    14: ((0, 0, 1, 0, 0, 0, 0), 0.0028, 0.098),
    18: ((0, 1, 1, 1, 1, 0, 1), 0.018, 0.178),
    57: ((195, 0, 23, 15, 16, 55, 4), 0.038, 42.64),
}


def terminal(sheet):
    sector, _, launch, labels = pv.guide.open_guide(sheet, [3], [1])
    gates = pv.guide.gates(sector)
    a = launch
    for t in range(1, max(SETTINGS) + 1):
        a = pv.guide.advance(gates[(t - 1) % len(gates)], a)
        if t in SETTINGS:
            yield t, np.stack([pv.guide.effect(a, m) for m in (labels == 1).T])


def calibration(effects, weights, lo, hi):
    score = np.einsum("i,ijk->jk", weights, effects)
    centre = float(score.sum().real / 20)
    r = score - centre * n.ID
    assert np.max(abs(r.sum(axis=1))) < 1e-12
    assert not n.Q.sum(axis=1).any()
    v = n.ID[:, :-1] - n.ID[:, [-1]]
    ext = eigvalsh(v.T @ r @ v, v.T @ n.Q @ v)[[0, -1]]
    assert lo < ext[0] < ext[1] < hi
    return score, centre, ext


def report():
    sheet = pv.guide.registration()["1235"]
    arms = {
        "uniform": np.ones_like(n.ID) / 20,
        "blank": n.ID / 20,
        "U_plus": (n.ID + n.ID[::-1]) / 20,
        "U_minus": (n.ID - n.ID[::-1]) / 20,
        "D_plus": pv.lc.prepare(1),
        "D_minus": pv.lc.prepare(-1),
    }
    q = {key: float(np.vdot(n.Q, x).real) for key, x in arms.items()}
    # Evaluate Q on the uniform vector before the normalization by 20.
    # Its exact row sums vanish even in the finite word basis.
    assert abs(q["uniform"]) < 1e-13
    q["uniform"] = float(n.Q.sum().real) / 20
    stops = {}
    for t, effects in terminal(sheet):
        w, lo, hi = SETTINGS[t]
        score, c, ext = calibration(effects, w, lo, hi)
        readings = {}
        for key, x in arms.items():
            mean = float(np.vdot(score, x).real)
            if key == "uniform":
                # Both expressions evaluate the very same reference functional.
                assert abs(mean - c) < 1e-12
                mean = c
            excess = mean - c
            assert lo * q[key] - 1e-12 <= excess <= hi * q[key] + 1e-12
            readings[key] = dict(
                mean=mean, lower=max(0.0, excess / hi), upper=max(0.0, excess / lo)
            )
        stops[str(t)] = dict(
            weights=w,
            centre=c,
            extrema=ext.tolist(),
            bounds=[lo, hi],
            readings=readings,
        )
    return dict(
        manifest=json.loads(pv.guide.guide.OUT.read_text())["manifest"],
        order=[*sheet[0], sheet[1][3, 0][0]],
        exchange=q,
        stops=stops,
    )


if __name__ == "__main__":
    OUT.write_text(json.dumps(report(), indent=2) + "\n")
