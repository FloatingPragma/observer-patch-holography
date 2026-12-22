"""Predict signs from posted encounters and opening differences, without any hand outcomes."""

import json
from pathlib import Path

import numpy as np

from ...chime import ports
from ...unison_loom import reader
from ...unison_spindle import clock
from .. import records
from ..current.read import layers
from ..cycles.paths import arrangements

HERE = Path(__file__).parent
ROOT = HERE.parent / "quiet" / "sample"
PIN = "29d3bfdc11fa1de0e9c97343b57899851428d9b0a731b8cc04f033958bfcee9b"
WIDTH = 22
NAMES = ("nominal", "loom", "frozen", "identity_link", "half", "half_extra", "extra")
a, b = clock.LOW, clock.LOW * clock.RHO
RATES = np.array(
    [
        (a, b),
        (0, a),
        (0, 0),
        (a, b),
        (a / 2, b / 2),
        (a / 2, b / 2 + np.pi),
        (a, b + 2 * np.pi),
    ]
)


def predict(info, lab, contrast):
    mesh, L, R, u, v, x = arrangements(info, lab)
    if info["passes"] < WIDTH or len(contrast) != WIDTH:
        raise ValueError("incorrect prefix")
    h = np.tile(reader.RESET[None, :, None], (mesh.n, 1, len(NAMES)))
    ask = np.zeros((WIDTH, mesh.n), bool)
    moved = np.zeros_like(ask)
    probabilities = []
    phase = np.exp(-1j * RATES)
    for t, diff in enumerate(contrast):
        pulse = reader.pulses(ports.H[mesh.port], np.sqrt(reader.S) * diff / 2)
        if not t:
            link = pulse.copy()
            field = np.zeros_like(link)
        gain = x[t] - u[t]
        swap = (gain != 0) & ((u[t] + v[t]) % 2 == 1)
        ask[t, mesh.pair[gain != 0].ravel()] = True
        moved[t, mesh.pair[swap].ravel()] = True
        axial = clock.AXIS @ h[:, :3]
        h[:, :3] = axial + (h[:, :3] - axial) * phase[:, 0]
        h[:, 3:] *= phase[:, 1]
        for ids in layers(mesh, L[t], R[t]):
            i, j = mesh.pair[ids].T
            h[i] = pulse[ids] @ h[i]
            h[j] = reader.adjoint(pulse[ids]) @ h[j]
            ids = ids[swap[ids]]
            i, j = mesh.pair[ids].T
            left, right = h[i], h[j]
            h[i], h[j] = reader.adjoint(link[ids]) @ right, link[ids] @ left
            k = NAMES.index("identity_link")
            h[i, :, k], h[j, :, k] = right[:, :, k], left[:, :, k]
        which = np.flatnonzero(ask[t])
        phase_test = np.where(which % 2, -1j, 1)
        probabilities.append(
            abs(h[which, 0] + phase_test[:, None] * h[which, 3]) ** 2 / 2
        )
        h[which] = reader.RESET[:, None]
        _, gradient = reader.loops_and_gradient(mesh, link)
        field += gain[:, None, None] * reader.Y - reader.H * gradient
        link = link @ reader.drift(field)
    return np.concatenate(probabilities), ask, moved[ask]


def score(p, signs):
    if not np.all((p > 0) & (p < 1)):
        raise ValueError("non-interior probability")
    loss = -np.log(np.where(signs[:, None] > 0, p, 1 - p)).sum(0)
    x = p[:, 0]
    mean = -np.sum(x * np.log(x) + (1 - x) * np.log1p(-x))
    sd = np.sqrt(np.sum(x * (1 - x) * np.log(x / (1 - x)) ** 2))
    return dict(
        signs=len(x),
        loss=loss[0],
        mean=mean,
        sd=sd,
        z=(loss[0] - mean) / sd,
        advantage=dict(zip(NAMES[1:], loss[1:] - loss[0], strict=True)),
    )


def run():
    if records.booking.digest(ROOT / "manifest.json") != PIN:
        raise ValueError("archive changed")
    manifest = json.loads((ROOT / "manifest.json").read_bytes())
    seals = json.loads((ROOT / "receipts.json").read_bytes())
    rows = {}
    for key, pin in manifest["cases"].items():
        info, tape, hands, receipts = records.receive(ROOT, key, pin)
        if receipts != seals[key] or [r["receiver"] for r in receipts] != [0, 319]:
            raise ValueError("different receipts")
        p, ask, moved = predict(
            info, tape["lab"], tape["lo"][:WIDTH] - tape["hi"][:WIDTH]
        )
        np.testing.assert_array_equal(abs(hands[:WIDTH]), ask)
        y = hands[:WIDTH][ask]
        rows[key] = dict(
            all=score(p, y),
            moved=score(p[moved], y[moved]),
            alias_error=np.max(abs(p[:, 0] - p[:, -1])),
        )
    if len(rows) != 12:
        raise ValueError("incomplete sample")
    return dict(manifest=PIN, width=WIDTH, threshold=np.log(12 * 5 / 0.01), cases=rows)


if __name__ == "__main__":
    (HERE / "scores.json").write_text(
        json.dumps(run(), indent=1, allow_nan=False) + "\n"
    )
