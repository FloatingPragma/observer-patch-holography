"""One switching cycle on two stationary six-holder determinant preparations."""

from hashlib import sha256
import json
from pathlib import Path

import numpy as np

from . import count_energy as c
from ..row_13 import whole_release as w
from ..row_13.joint_rates import replay

UNIT = 10**10
LINES = (30, 28)


def inputs(data, raw):
    """Select the measured isolated rays independently on both sides."""
    words = c.f.WORDS
    lookup = {tuple(v): j for j, v in enumerate(np.where(words == 4, 0, words))}
    mask = w.divisions(data[0])[:, 2]
    amplitudes = 1
    phase = 1
    for offset, side in ((0, "left"), (6, "right")):
        u = c.f.half(offset == 0)[0]
        z, v = np.linalg.eig(u)
        ids = np.argsort(-np.angle(z) % (2 * np.pi))[list(LINES)]
        a = v[:, ids]
        assert np.linalg.norm(u @ a - a * z[ids]) < 1e-12
        measured = np.array(raw[side]["sweep"])[list(LINES)] / raw["unit"]
        assert np.max(abs(c.ports(z[ids]) - measured)) < 1e-8
        neutral = [lookup[tuple(row)] for row in np.where(words == 4, 0, words)]
        assert np.linalg.norm(a - a[neutral]) < 1e-11
        idx = [lookup[tuple(row)] for row in data[0][mask, offset : offset + 6]]
        amplitudes = amplitudes * (np.sqrt(2) * a[idx])
        phase = phase * z[ids]
    return w.columns(data, mask) @ amplitudes, phase


def observe(data, v, active):
    words, stride, codes, cuts = data
    a = v.reshape(len(words), 5, len(LINES))
    swaps = w.p.e.projection()[0]
    weight = np.sum(abs(a) ** 2, axis=1)
    assert np.max(abs(weight.sum(0) - 1)) < 1e-11

    def odd(k):
        col = codes + (words[:, k + 1] - words[:, k]) * (stride[k] - stride[k + 1])
        b = a[codes.searchsorted(col)]
        both = (words[:, k] == 1) & (words[:, k + 1] == 1)
        rank = (words[:, :k] == 1).sum(1)
        for j, s in enumerate(swaps):
            m = both & (rank == j)
            b[m] = s @ b[m]
        return np.sum(abs(a - b) ** 2, axis=(0, 1)) / 4

    fields = weight.T @ (cuts**2)
    signs = np.stack([odd(k) for k in c.f.LAYERS[0]], axis=1)
    total = np.sum(v.conj() * (active @ v), axis=0).real
    assert np.max(abs(total - fields.sum(1) / 108 - np.pi / 2 * signs.sum(1))) < 1e-11
    middle = weight.T @ (cuts[:, 5, None] ** 2 == [0, 1, 9, 16])
    assert np.max(abs(middle.sum(1) - 1)) < 1e-11
    return np.rint(UNIT * np.column_stack((middle, signs, total))).astype(int).tolist()


def read(mounted=False):
    source = Path(c.__file__).with_suffix(".json").read_bytes()
    raw = json.loads(source)
    route = c.f.e.m.route(12, mounted)
    assert all(raw[k] == v for k, v in route.items())
    assert route["layers"] == list(map(list, c.f.LAYERS))
    assert raw["manifest"] == c.f.e.m.source(mounted)[0]["manifest_sha256"]
    data, _ = w.p.layout()
    start, z = inputs(data, raw)
    step = w.p.advance(data)
    bank = tuple(w.p.costs(data))
    active = bank[0]
    switches = []

    def change(v, n):
        m = (bank[(n + 1) % 4] @ v) - (bank[n] @ v)
        return np.sum(v.conj() * m, axis=0).real

    x = start.copy()
    for n in range(3):
        step(x, n)
        switches.append(change(x, n))
    wait = x * np.repeat(np.exp(-1j * np.sum(data[3] ** 2, axis=1) / 108), 5)[:, None]
    assert np.linalg.norm(wait - start * z) < 1e-11
    step(x, 3)
    switches.append(change(x, 3))
    return dict(
        **route,
        manifest=raw["manifest"],
        count_sha256=sha256(source).hexdigest(),
        unit=UNIT,
        lines=list(LINES),
        columns=[
            "zero",
            "one",
            "nine",
            "sixteen",
            "odd8",
            "odd4",
            "odd0",
            "first_generator",
        ],
        switches=np.rint(UNIT * np.array(switches)).astype(int).tolist(),
        launch=observe(data, start, active),
        isolated=observe(data, wait, active),
        joined=observe(data, x, active),
    )


verify = replay("switches", "launch", "isolated", "joined")

if __name__ == "__main__":
    c.f.e.cli(read, __file__, verify=verify)
