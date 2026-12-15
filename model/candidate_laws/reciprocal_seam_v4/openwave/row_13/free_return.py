"""A one-sweep release fringe for excluding sharp gaps at arbitrary ages."""

from hashlib import sha256
import json
from math import pi
from pathlib import Path

import numpy as np
from scipy.linalg import expm

from . import neutral_reach as n

OUT = Path(__file__).with_suffix(".json")


def fringe(side, path, slots):
    data, lines = n.pair.lines(side, json.loads(path.read_bytes()))
    guide, _ = n.pair.t.f.panel(side)
    assert all(np.array_equal(a, b) for a, b in zip(guide.data, data, strict=True))
    x = lines.reshape(-1, 2)
    z = x.copy()
    cut = -3 * int(side == "P")
    for t in range(1, 8):
        z = guide.layer(np.flatnonzero(slots[-9:] == t)) @ z
        if t == slots[-10]:
            # The one transfer onto the open extension cannot come back.
            for label in [1, 4, 5]:
                q = n.pair.t.m.Q[label]
                d = ((cut + q) ** 2 - cut**2) / 108
                h = np.diag([0, d]) + pi / 4 * np.array([[1, -1], [-1, 1]])
                stay = expm(-1j * h)[0, 0]
                z[np.repeat(data[0][:, 0] == label, 5)] *= stay
    overlap = x.conj().T @ z
    np.testing.assert_allclose(
        overlap, full(side, data[0], lines, guide.signs, slots), atol=1e-11, rtol=0
    )
    response = -(overlap + overlap.conj().T) / 2
    return n.pair.t.facts((np.eye(2) + response) / 2)


def full(side, words, lines, signs, slots):
    # Keep the entire first opening live, even terms discarded by the shortcut.
    w = np.unique(
        np.concatenate([np.insert(words, j, 0, axis=1) for j in range(11)]), axis=0
    )
    stride = 6 ** np.arange(10, -1, -1, dtype=np.int64)
    codes = w @ stride
    cut = -3 * int(side == "P")
    field = np.cumsum(np.array(n.pair.t.m.Q)[w], axis=1) + cut
    assert not field[:, -1].any()
    where = codes.searchsorted(words @ stride[1:])
    assert not w[where, 0].any() and np.array_equal(w[where, 1:], words)
    v = np.zeros((len(w), 5, 2), complex)
    v[where] = lines
    turns = [(np.eye(5) + s - 1j * (np.eye(5) - s)) / 2 for s in signs]
    phase = np.exp(-1j * ((field**2).sum(1) - cut**2) / 108)[:, None, None]
    for t in range(1, 8):
        v *= phase
        for k in np.flatnonzero(slots[-10:] == t):
            n.pair.t.m.gate(k, (w, stride, codes, field), turns)(v)
    np.testing.assert_allclose(n.pair.t.gram(v), np.eye(2), atol=1e-11, rtol=0)
    return lines.reshape(-1, 2).conj().T @ v[where].reshape(-1, 2)


def read():
    _, slots = n.chart()
    paths = [n.pair.N_PHASE, n.pair.P_PHASE]
    return dict(
        manifest=json.loads(n.f.OUT.read_bytes())["manifest"],
        inputs={p.name: sha256(p.read_bytes()).hexdigest() for p in [n.f.OUT, *paths]},
        unit=n.UNIT,
        hits={
            side: fringe(side, path, slots)
            for side, path in zip("NP", paths, strict=True)
        },
    )


if __name__ == "__main__":
    OUT.write_text(json.dumps(read(), indent=2) + "\n")
