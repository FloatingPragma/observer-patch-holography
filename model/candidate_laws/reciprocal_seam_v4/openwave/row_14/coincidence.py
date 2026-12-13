"""Identify the launch class and read the radial charge on the same attempts."""

from hashlib import sha256
import json
from pathlib import Path

import numpy as np

from . import centre as c
from ..row_13 import escape as e


def geometry(w):
    occupied = np.nonzero(w != 0)[1].reshape(-1, 10)
    labels = w[w != 0].reshape(-1, 10)
    nine = occupied[:, :9]
    distance = abs(9 * nine - nine.sum(axis=1)[:, None])
    shell = np.maximum(1, (distance + 8) // 9)
    assert shell.max() == 6
    signed = np.asarray(e.m.Q)[labels[:, :9]]
    bands = np.array([(signed * (shell == r)).sum(1) for r in range(1, 7)])
    triples = ((labels[:, :9] >= 4).reshape(-1, 3, 3).sum(2) == 1).all(1)
    return labels[:, 9], bands, triples


def fragments(data, chart):
    """Detector nuisance line plus two sharp age controls."""
    swaps, d = e.projection()
    turns = [(np.eye(5) + a - 1j * (np.eye(5) - a)) / 2 for a in swaps]
    w, _, _, cuts = data
    live = w == 1
    cross = live[:, 5] & live[:, 6] & (live[:, :6].sum(1) == 3)
    line = np.tile(d.astype(complex), (len(w), 1))
    line[cross] = turns[2] @ d
    # Lexicographically first minimum determinant pair at a central gap.
    q = (cuts**2).sum(1)
    j = int(np.flatnonzero((q == 12) & (w[:, 5] == 0) & (w[:, 6] == 0))[0])
    x = np.zeros((len(w), 5, 1), complex)
    x[j, :, 0] = d
    gates = [e.m.gate(k, data, turns) for k in range(11)]
    phase = np.exp(-1j * q / 108)[:, None, None]
    controls = []
    for _ in range(2):
        for layer in chart["layers"]:
            x *= phase
            for k in layer:
                gates[k](x)
        controls.append(x[:, :, 0].copy())
    return line, np.stack(controls, axis=2), w[j].tolist()


def detector(wrong, line):
    """The orthogonal complement uses neither target amplitudes nor shell weights."""
    inputs = np.concatenate((line[:, :, None], wrong), axis=2)
    u, s, _ = np.linalg.svd(inputs, full_matrices=True)
    r = u[:, :, 4].conj()
    assert s.min() > 0.000035
    np.testing.assert_allclose((r[:, None] @ inputs), 0, atol=1e-13, rtol=0)
    return r, float(s.min())


def effects(weights, z):
    gram = z.conj()[:, :, None] * z[:, None, :]
    return (weights @ gram.reshape(-1, 36)).reshape(-1, 6, 6)


def trial(side, v, line, controls, layout):
    last, bands, triples = layout
    mask = last == 4 + side
    col = slice(3 * side, 3 * side + 3)
    other = slice(3, 6) if side == 0 else slice(0, 3)
    x = v[mask]
    r, minimum = detector(x[:, :, other], line[mask])
    z = (r[:, None] @ x)[:, 0]
    split = (r[:, None] @ controls[mask])[:, 0]
    tag = triples[mask]
    weights = np.vstack((np.ones(len(x)), bands[:, mask] / 3))
    assert np.all(bands[:, mask].sum(0) == 3 * side)
    banks = {}
    bounds = {}
    for name, g in (("all", weights), ("triples", weights * tag)):
        forms = effects(g, z)
        banks[name] = [c.f.measure(a) for a in forms]
        bounds[name] = np.linalg.eigvalsh(forms[:, col, col])[:, [0, -1]].tolist()
    # Erasing all conditional colour information leaves each tag at trace / 5.
    erased = x.reshape(-1, 6)
    return dict(
        words=len(x),
        minimum_singular=minimum,
        wrong_total=float(np.linalg.norm(z[:, other]) ** 2),
        erased_floor=float(np.linalg.eigvalsh(erased.conj().T @ erased)[0] / 5),
        split_probabilities=(abs(split) ** 2).sum(0).tolist(),
        banks=banks,
        bounds=bounds,
    )


def read(mounted=False):
    raw = Path(c.__file__).with_suffix(".json").read_bytes()
    prior = json.loads(raw)
    chart = e.m.route(12, mounted)
    manifest = e.m.source(mounted)[0]["manifest_sha256"]
    assert prior["manifest"] == manifest and chart["layers"][-1] == [5]
    assert all(prior[k] == val for k, val in chart.items())
    data, _, _ = e.m.sector(12)
    layout = geometry(data[0])
    line, controls, split = fragments(data, chart)
    series = {}
    for t, w, v, *_ in e.stops(mounted, "release", c.STOPS):
        np.testing.assert_array_equal(w, data[0])
        series[str(t)] = {
            name: trial(side, v, line, controls, layout)
            for side, name in enumerate(("N", "P"))
        }
    return dict(
        manifest=manifest,
        **chart,
        centre_sha256=sha256(raw).hexdigest(),
        unit=c.f.UNIT,
        split=split,
        series=series,
    )


if __name__ == "__main__":
    e.cli(read, __file__)
