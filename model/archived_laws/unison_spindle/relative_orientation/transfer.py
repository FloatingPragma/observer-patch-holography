"""Transfer the field step to the first free turn, retaining the incoming route."""

import argparse
import json
from pathlib import Path
from math import log, sqrt

import numpy as np
from model.candidate_laws.chime import sphere
from model.candidate_laws.unison_spindle import clock
from . import orientation, panel, step


def prepare(info, tape, signs, control):
    grid = clock.reader.layout(info)
    hand = np.zeros((grid.n, 5, 3), complex)
    hand[:, :3, 0] = clock.AXIS @ clock.reader.RESET[:3]
    hand[:, :3, 1] = clock.reader.RESET[:3] - hand[:, :3, 0]
    hand[:, 3:, 2] = clock.reader.RESET[3:]
    turns = step.connection.turns(grid.port, tape["lo"][0] - tape["hi"][0])
    words = sphere._codes(info).reshape(grid.n, -1, 3)[:, 0].astype(int)
    ask = (words // 27 != words // 3 % 3).any(axis=1)
    if not np.array_equal(ask, signs[0] != 0) or not np.array_equal(
        ask, control[0] != 0
    ):
        raise ValueError("invalid read mask")
    count = np.zeros(grid.n, int)
    for indices in grid.visits:
        a, b = grid.pair[indices].T
        u = turns[indices]
        hand[a] = u @ hand[a]
        hand[b] = clock.reader.adjoint(u) @ hand[b]
        code = words[a, grid.slot[indices, 0]]
        moving = (abs(code // 27 - code // 9 % 3) == 1) & (code // 27 != code // 3 % 3)
        left, right = a[moving], b[moving]
        link = u[moving]
        hand[left], hand[right] = (
            clock.reader.adjoint(link) @ hand[right],
            link @ hand[left],
        )
        count[left], count[right] = count[right] + 1, count[left] + 1
    if np.any((count > 0) & ~ask):
        raise ValueError("missing moving hand")
    ids = np.flatnonzero(ask)
    coeff = (hand[ids, 0] + np.where(ids % 2, -1j, 1)[:, None] * hand[ids, 3]) / sqrt(2)
    return coeff, count[ids], signs[0, ids] > 0, control[0, ids] > 0


def score(coeff, outcomes, omega, mid):
    turn = np.exp(-1j * omega * mid)
    a = coeff @ turn
    w = 2 * np.real(a.conj() * (coeff @ (-1j * omega * turn)))
    matrix = coeff.conj().T @ (coeff * w[:, None])
    reading = float(w @ outcomes)
    tolerance = sqrt(log(2000) * (w @ w) / 2)

    def prediction(times):
        v = np.exp(-1j * np.asarray(times)[..., None] * omega)
        return np.sum((v.conj() @ matrix) * v, axis=-1).real

    cells = step.CELLS
    upper = sqrt(0.5)
    times = upper * ((np.arange(cells) + 0.5) / cells)
    # Differentiate each finite harmonic of the weighted forecast.
    rate = np.sum(abs(matrix) * abs(omega[:, None] - omega))
    pad = rate * upper / (2 * cells) + 1.0e-7
    mask = abs(prediction(times) - reading) <= tolerance + pad
    edges = np.flatnonzero(np.diff(np.r_[False, mask, False].astype(int)))
    return dict(
        n=len(outcomes),
        observed=reading,
        allowance=tolerance,
        expected=prediction([0, mid, 1 / 3]).tolist(),
        retained=(edges.reshape(-1, 2) * upper / cells).tolist(),
    )


def evaluate(panel_inputs, field):
    ((lo, hi),) = field["common"]
    mid = (sqrt(lo) + sqrt(hi)) / 2
    inputs = [
        prepare(info, tape, s, c)
        for key, info, tape, s, c in orientation.measure.matched(panel_inputs)
    ]
    if len(inputs) != field["used"] or field["omitted"]:
        raise ValueError("complete common panel required")
    coeff, count, s, c = [np.concatenate(col) for col in zip(*inputs, strict=True)]
    groups = {
        "stationary": count == 0,
        "one": count == 1,
        "several": count >= 2,
        "all": count >= 0,
    }
    out = dict(midpoint=mid)
    for name, y, rate in (("spindle", s, [0, 1, clock.RHO]), ("loom", c, [0, 0, 1])):
        out[name] = {
            k: score(coeff[sel], y[sel], np.array(rate) * np.pi / 2, mid)
            for k, sel in groups.items()
        }
    return out


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root", type=Path)
    opt = parser.parse_args()
    saved = json.loads(Path(__file__).with_name("measured.json").read_bytes())
    print(
        json.dumps(
            evaluate(
                panel.deliveries(opt.root, saved["pins"]), saved["results"]["step"]
            ),
            indent=2,
            allow_nan=False,
        )
    )
