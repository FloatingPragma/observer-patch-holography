"""Release a tagged nine into two genuine vacant places on the enrolled path."""

from hashlib import sha256
from itertools import combinations
import json
from pathlib import Path

import numpy as np

from . import finite_threshold as f

m = f.cuts.m
OUT = Path(__file__).with_suffix(".json")
UNIT = 10**12


def extension(g, side):
    w0 = g.data[0]
    body = np.unique(w0[w0 != 0].reshape(-1, 9), axis=0)
    w = np.zeros((220, len(body), 12), dtype=int)
    for block, keep in zip(w, combinations(range(12), 9), strict=True):
        block[:, keep] = body
    w = w.reshape(-1, 12)
    stride = 6 ** np.arange(11, -1, -1, dtype=np.int64)
    w = w[(w @ stride).argsort()]
    codes = w @ stride
    assert np.all(np.diff(codes) > 0)
    cuts = np.cumsum(np.array(m.Q)[w], axis=1) - 3 * int(side == "P")
    assert not cuts[:, -1].any()
    source = codes.searchsorted(g.data[2])
    np.testing.assert_array_equal(w[source, 2:], w0)
    np.testing.assert_array_equal(cuts[source, 2:], g.data[3])
    return (w, stride, codes, cuts), source


def groups(w, minority):
    ordered = w[w != 0].reshape(-1, 3, 3)
    valid = ((ordered == 1).sum(2) == 2).all(1)
    return [valid & (ordered[:, k] == minority).any(1) for k in range(3)]


def gram(x):
    x = x.reshape(-1, 2)
    return x.conj().T @ x


def facts(h):
    p = f.cuts.s.probes()
    hits = np.diag(p.conj().T @ h @ p).real
    return np.rint(UNIT * hits).astype(np.int64).tolist()


def release(g, x, side, layers):
    minority = 4 if side == "N" else 5
    even = np.eye(5)
    for k in (0, 2, 4):
        even = even @ (np.eye(5) + g.signs[k]) / 2
    assert np.linalg.norm(even @ g.det) < 1e-13
    data, source = extension(g, side)
    w, _, _, cuts = data
    tags = groups(w, minority)
    incident = (w[source, 2] == 1) & (w[source, 11] == 1)
    entries = np.concatenate(
        [
            even @ x.reshape(-1, 5, 2) * (tag[source] & incident)[:, None, None]
            for tag in tags
        ],
        axis=2,
    )
    v = np.zeros((len(w), 5, 8), complex)
    v[source, :, :6] = entries
    v[source, :, 6:] = x.reshape(-1, 5, 2)
    transforms = [(np.eye(5) + t - 1j * (np.eye(5) - t)) / 2 for t in g.signs]
    gates = [m.gate(k, data, transforms) for k in range(11)]
    phase = np.exp(-1j * (cuts**2).sum(1) / 108)[:, None, None]

    def tagged():
        return sum(gram(y) for y in np.split(v[:, :, :6], 3, axis=2))

    initial = tagged()
    upper = gram(x.reshape(-1, 5, 2)[w[source, 2] == 4])
    vacancy = gram(x.reshape(-1, 5, 2)[w[source, 2] == 0])
    np.testing.assert_allclose(
        upper, (1 + int(side == "P")) * vacancy, rtol=0, atol=1e-12
    )
    occupied = np.eye(2) - vacancy
    for j in range(9):
        assert np.linalg.norm(v[w[:, 0] == 4, :, :6]) < 1e-12
        if j < 5:
            assert np.linalg.norm(v[w[:, 0] == 4]) < 1e-12
        if j == 1:
            # Exchange against a fresh vacancy. Measure odd before the opening.
            swap = data[2] + (w[:, 2] - w[:, 1]) * (data[1][1] - data[1][2])
            delta = v - v[data[2].searchsorted(swap)]
            np.testing.assert_allclose(
                gram(delta[:, :, 6:]) / 4, occupied / 2, rtol=0, atol=1e-12
            )
            np.testing.assert_allclose(
                sum(gram(y) for y in np.split(delta[:, :, :6], 3, axis=2)) / 4,
                initial / 2,
                rtol=0,
                atol=1e-12,
            )
            del delta
        v *= phase
        for k in layers[j % 4]:
            gates[k](v)
        if j == 4:
            free = gram(v[(w[:, 0] == 4) & (w[:, 1] == 0), :, 6:])
            np.testing.assert_allclose(free, upper / 4, rtol=0, atol=1e-12)
            np.testing.assert_allclose(gram(v[:, :, 6:]), np.eye(2), rtol=0, atol=1e-12)
            v = v[:, :, :6].copy()
        if j == 1:
            candidate = sum(
                gram(y[w[:, 3] == 4]) for y in np.split(v[:, :, :6], 3, axis=2)
            )
    np.testing.assert_allclose(tagged(), initial, rtol=0, atol=1e-12)
    escaped = w[:, 0] == 4
    any_u = sum(gram(y[escaped]) for y in np.split(v[:, :, :6], 3, axis=2))
    escaped &= w[:, 1] == 0
    leak = sum(gram(y[escaped]) for y in np.split(v[:, :, :6], 3, axis=2))
    same = sum(
        gram(even @ y[escaped & tag])
        for tag, y in zip(tags, np.split(v[:, :, :6], 3, axis=2), strict=True)
    )
    e = 0 if side == "N" else -3
    omega = np.hypot(m.RATE, (2 * e + 1) / 216)
    p = (m.RATE * np.sin(omega) / omega) ** 2
    np.testing.assert_allclose(any_u, candidate * p / 4, rtol=0, atol=1e-12)
    np.testing.assert_allclose(leak, any_u * (1 - p * p), rtol=0, atol=1e-12)
    return dict(
        free_gap_five=facts(free),
        opening_odd=facts(occupied / 2),
        arrival=facts(any_u),
        launch=facts(initial),
        candidate=facts(candidate),
        escape=facts(leak),
        same=facts(same),
    )


def run():
    chart = m.route(12, False)
    chart["companion"] = m.route(13, False)["holders"][0]
    base = f.OUT.read_bytes()
    ref = json.loads(base)
    assert ref["holders"] == chart["holders"][2:]
    assert all(
        [k - 2 for k in row if k >= 2] == old
        for row, old in zip(chart["layers"], ref["layers"], strict=True)
    )
    assert f.cuts.s.wiring(False)["manifest"] == ref["manifest"]
    chart.update(
        manifest=ref["manifest"], threshold_sha256=sha256(base).hexdigest(), unit=UNIT
    )
    for side in "NP":
        g, _ = f.panel(side)
        x = f.low_launch(side, g)
        chart[side] = release(g, x, side, chart["layers"])
    return chart


if __name__ == "__main__":
    print(json.dumps(run(), indent=2))
