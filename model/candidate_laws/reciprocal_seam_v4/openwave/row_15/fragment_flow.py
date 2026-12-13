"""Follow isolated determinant prices by an empty cut, allowing interior crossings."""

from hashlib import sha256
import json
from pathlib import Path

import numpy as np
from scipy.linalg import schur

from . import count_energy as c
from ..row_13 import whole_release as w

TAU = 2 * np.pi


def blocks():
    """Integer bases are twice orthonormal. Reflection reverses positions only."""
    words = c.f.WORDS
    ids = {tuple(w): j for j, w in enumerate(words)}
    eye = np.eye(len(words), dtype=np.int64)

    def perm(w):
        return eye[[ids[tuple(v)] for v in w]]

    mirror = perm(words[:, ::-1])
    swap = perm(np.array([4, 1, 2, 3, 0, 5])[words])
    mixed = mirror @ swap
    lay = []
    for layer in c.f.LAYERS:
        a = np.zeros_like(eye)
        for j in layer:
            if j < 5:
                w = words.copy()
                w[:, [j, j + 1]] = words[:, [j + 1, j]]
                z = perm(w)
                z[(words[:, j] == 1) & (words[:, j + 1] == 1)] *= -1
                a += eye - z
        lay.append(a)
    ops = np.array([np.diag(c.f.SQUARES), *lay])
    assert c.f.SQUARES.max() == 32
    for s in (1, -1):
        for t in (1, -1):
            v = eye + s * mirror + t * swap + s * t * mixed
            v = v[:, np.argmax(v != 0, axis=0) == np.arange(len(words))]
            assert np.array_equal(v.T @ v, 4 * np.eye(30))
            h = (v.T @ ops @ v) // 4
            assert np.array_equal(ops @ v, v @ h)
            yield (s, t), v, h


def layers(h):
    return h[0] / 108 + h[1:] * np.pi / 4


def sample(h, d):
    bank = layers(h)
    vals, vec = np.linalg.eigh(bank)
    u = np.eye(30)
    for turn in (vec * np.exp(-1j * d * vals[:, None, :])) @ vec.transpose(0, 2, 1):
        u = turn @ u
    z, v = schur(u, output="complex")
    q = -np.angle(z.diagonal()) % TAU
    order = q.argsort()
    q = q[order]
    n = round((d * np.trace(sum(bank)) - sum(q)) / TAU)
    assert 0 <= n <= len(q)
    q[:n] += TAU
    return q, v[:, order], n


def cover(h):
    # Each centre will be independently certified on a dyadic interval.
    def split(left, right):
        assert right - left > 1e-10
        mid = (left + right) / 2
        q, _, _ = sample(h, mid)
        margin = TAU - np.ptp(q)
        if margin > 16 * (right - left) + 3e-6:
            yield left, right, margin
        else:
            yield from split(left, mid)
            yield from split(mid, right)

    return list(split(0, 1))


def differences(side, unit, q):
    xy = 2 * np.array(side["sweep"]) / unit - 1
    z = xy[:, 0] + 1j * xy[:, 1]
    bins = np.array(side["history"])
    assert np.min(np.diff(np.sort(bins, axis=1), axis=1)[:, -1]) > 0.116 * unit
    dist = abs(np.exp(-1j * q[:, None]) - z)
    assert np.max(dist.min(1)) < 1e-7
    ids = dist.argmin(1)
    old = -np.angle(z[ids]) % TAU + TAU * bins[ids].argmax(1)
    delta = np.rint((q - old) / TAU).astype(int)
    assert np.max(abs(q - old - TAU * delta)) < 1e-7
    return ids, [[int(k), int(d)] for k, d in zip(ids, delta, strict=True) if d]


def at_bridge():
    """Embed the even-even pair with all six neutral orders coherent."""
    (s, t), basis, h = next(blocks())
    assert s == t == 1
    q, rays, _ = sample(h, 1)
    k = np.argmin(q)
    x = basis @ rays[:, k] / 2
    y = x.conj() * np.exp(-1j * c.f.SQUARES / 108)
    words = c.f.WORDS
    ids = {tuple(v): j for j, v in enumerate(np.where(words == 4, 0, words))}
    assert len(ids) == 60
    data, _ = w.p.layout()
    mask = w.divisions(data[0])[:, 2]
    i, j = (
        [ids[tuple(v)] for v in data[0][mask, start : start + 6]] for start in (0, 6)
    )
    launch = w.columns(data, mask) @ (2 * x[i] * y[j])
    assert abs(np.linalg.norm(launch) - 1) < 1e-12
    step = w.p.advance(data)
    z = launch[:, None].copy()
    for j in range(3):
        step(z, j)
    control = z[:, 0] * np.repeat(np.exp(-1j * np.sum(data[3] ** 2, 1) / 108), 5)
    assert np.linalg.norm(control - np.exp(-2j * q[k]) * launch) < 1e-11
    step(z, 3)

    def meter(v):
        return float(np.sum(abs(v.reshape(-1, 5)[data[3][:, 5] != 0]) ** 2))

    return dict(wait=meter(control), joined=meter(z))


def read(mounted=False):
    raw = Path(c.__file__).with_suffix(".json").read_bytes()
    data = json.loads(raw)
    route = c.f.e.m.route(12, mounted)
    assert all(data[k] == v for k, v in route.items())
    assert route["layers"] == list(map(list, c.f.LAYERS))
    assert data["manifest"] == c.f.e.m.source(mounted)[0]["manifest_sha256"]
    sections = []
    used = []
    for (s, t), _, h in blocks():
        cells = cover(h)
        q, _, n = sample(h, 1)
        ids, changes = differences(data["left"], data["unit"], q)
        ids2, changes2 = differences(data["right"], data["unit"], q)
        assert np.array_equal(ids, ids2) and changes == changes2
        used.extend(ids)
        sections.append(
            dict(
                reflection=s,
                neutral=t,
                electric_trace=int(h[0].trace()),
                exchange_trace=int(sum(h[1:]).trace()),
                cells=len(cells),
                tightest_centre_gap=round(float(min(r[2] for r in cells)), 9),
                turns=n,
                minimum=float(q.min()),
                maximum=float(q.max()),
                changed_lines=changes,
            )
        )
    assert sorted(used) == list(range(120))
    return dict(
        manifest=data["manifest"],
        count_sha256=sha256(raw).hexdigest(),
        nonzero_middle=at_bridge(),
        sections=sections,
    )


if __name__ == "__main__":
    c.f.e.cli(read, __file__)
