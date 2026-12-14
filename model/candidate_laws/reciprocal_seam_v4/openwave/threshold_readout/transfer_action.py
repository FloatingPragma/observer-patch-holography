"""Signed transfer at a held boundary. One N line supplies the reference."""

from hashlib import sha256
import json
from pathlib import Path

import numpy as np
from scipy.linalg import inv
from scipy.sparse import csr_matrix

from . import sign_action as a

h = a.h
STOPS = (0, 1, 2, 3, 32)
BIAS = (0.0, 0.001)


def match(g):
    """For N layouts, swap the next L after the unique U on the non-colour cycle."""
    w = g.data[0]
    n = np.flatnonzero(w[:, 9] == 4)
    p = np.flatnonzero(w[:, 9] == 5)
    index = {tuple(w[i]): j for j, i in enumerate(p)}
    slots, paired = [], []
    for line in w[n]:
        holes = np.flatnonzero(line[:9] != 1)
        (i,) = np.flatnonzero(line[holes] == 4)
        j = holes[(i + 1) % 3]
        mate = line.copy()
        mate[j], mate[9] = 4, 5
        slots.append(j)
        paired.append(index[tuple(mate)])
    assert sorted(paired) == list(range(252))
    return n, p, np.asarray(slots), np.asarray(paired)


def ports(g, wires, arms, signs):
    """Joint frequencies by quadrature, matched ray, first sign and terminal sign."""
    n, p, slots, paired = wires
    view = np.zeros((2, 252, 5, 2, 2))
    for j in range(9):
        # Book the same routing for both alternatives before any selection.
        routed, dest = arms, np.arange(len(g.data[0]))
        for k in range(j, 8):
            swap, ix = g.gates[k]
            routed, dest = swap @ routed, ix[dest]
        picked = slots == j
        left, right = dest[n[picked]], dest[p[paired[picked]]]
        assert np.array_equal(g.gates[8][1][left], right)
        assert (g.data[0][left, 8:] == [5, 4]).all()
        # Same first eight stocks and positive ranks. No U/L order mark.
        blocks = routed.reshape(-1, 5, 2)
        x, y = signs.T @ blocks[left], signs.T @ blocks[right]
        for i, turn in enumerate((1, -1j)):
            for b, sign in enumerate((1, -1)):
                view[i, picked, :, :, b] = abs(x + sign * turn * y) ** 2 / 2
        assert np.max(view[:, picked].sum((1, 2, 3, 4))) <= 1 + 1e-12
    return view.reshape(2, -1, 2, 2)


def records(g, wires, x, signs):
    n = wires[0]
    source = np.zeros(g.eye.shape[0], complex)
    source.reshape(-1, 5)[n] = x.reshape(-1, 5)
    swapped = g.gates[8][0] @ source
    arms = np.column_stack((source + swapped, source - swapped)) / 2
    rates = (abs(arms) ** 2).sum(0)
    assert abs(sum(rates) - 1) < 1e-13
    arms = np.tile(arms, 2)
    bias = np.repeat(BIAS, 2)
    phase = np.exp(1j * np.outer(np.repeat(g.data[-1][:, 8], 5) / 3, bias))
    steps = [g.layer(layer) for layer in h.m.LAYERS]
    readings = []
    for n in range(max(STOPS) + 1):
        if n in STOPS:
            assert max(abs((abs(arms) ** 2).sum(0) - np.tile(rates, 2))) < 1e-11
            readings.append([ports(g, wires, arm, signs) for arm in np.hsplit(arms, 2)])
        if n < max(STOPS):
            for gate in steps:
                arms = gate @ arms
            arms *= phase
    raw = np.array(readings)
    quadratures = np.einsum("tbhkij,i,j->tbhk", raw, [1, -1], [1, -1])
    return rates, raw, quadratures[:, :, 0] + 1j * quadratures[:, :, 1]


def weights(v, r, target):
    k = -v.imag
    t = -(v.real @ v.imag + v.imag @ v.real)
    i = np.arange(len(r))
    s = np.linalg.norm(r.reshape(-1, 5), axis=1)
    d = csr_matrix((r / s[i // 5], (i, i // 5)), shape=(len(r), len(s)))
    for first, second, scale, end in (
        (k, t, r, r * target),
        (d.T @ k @ d, d.T @ t @ d, s, s * target[::5]),
    ):
        j = inv(first)
        assert np.linalg.norm(first @ j - np.eye(len(j))) < 1e-8
        assert np.linalg.norm(j) < 10000
        row = np.array([-end @ first @ j.T, end @ second @ j]) / scale
        yield np.repeat(row, len(r) // len(scale), axis=1)


def forecast(w, reports):
    scale = np.ceil(np.max(abs(w), axis=1)).astype(int)
    score = np.sum(w * reports[1:3, 0].real, axis=1)
    # Uniform choice of one of nine routes. No event selection in the denominator.
    return dict(scales=scale.tolist(), yes=a.record(0.5 + score / (18 * scale)))


def read(mounted=False):
    chart = h.s.wiring(mounted)
    old = Path(a.__file__).with_suffix(".json").read_bytes()
    base = Path(h.clock.__file__).with_suffix(".json").read_bytes()
    assert sha256(base).hexdigest() == json.loads(old)["sector_clock_sha256"]
    clock = json.loads(base)
    data = Path(h.m.__file__).with_suffix(".json").read_bytes()
    assert sha256(data).hexdigest() == clock["sources"]["nine_meter.json"]
    assert all(clock[k] == v for k, v in chart.items())
    g = h.s.Guide()
    wires = match(g)
    n, p, slots, paired = wires
    sign = a.signs(g)
    angle = json.loads(data)["N"]["phase"] / h.s.UNIT
    x, _, gates, *_ = h.chart(4, angle, 3)
    ux = x
    for gate in gates:
        ux = gate @ ux
    u = np.vdot(x, ux)
    direction = clock["N"]["trials"][0]["first"] / h.s.UNIT
    line, _, outgoing, *_ = h.chart(5, angle + direction, 3)
    # Pair the P chart with the N reference and use its measured sign axes.
    rotate = sign.T @ x
    r = abs(rotate)
    assert min(r) > 0.000039
    phase = rotate / r
    ix = np.repeat(paired, 5) * 5 + np.arange(len(r)) % 5
    out = outgoing[3] @ outgoing[2] @ outgoing[1] @ outgoing[0]
    v = phase.conj()[:, None] * (sign.T @ out[ix][:, ix] @ sign).toarray() * phase / u
    t = phase.conj() * (sign.T @ line)[ix]
    assert np.linalg.norm(v.conj().T @ t - np.exp(1j * direction) * t) < 1e-9
    target = np.repeat(slots == 8, 5)
    # The 5 x 5 terminal basis acts identically in each matched layout.
    rates, raw, reports = records(g, wires, x, sign[:5, :5].toarray())
    for i in range(3):
        assert np.linalg.norm((reports[i, 0] / r) @ v.T - reports[i + 1, 0] / r) < 1e-11
    joint, coarse = [forecast(w, reports) for w in weights(v, r, target)]
    # One fixed filter on both settings. Its arbitrary phase uses the prompt.
    b = t.conj() / r
    b *= np.exp(-1j * np.angle(reports[0, 0] @ b))
    scale = int(np.ceil(max(abs(b))))
    # Uniform route and quadrature. Real and imaginary scores on separate copies.
    z = reports[[0, 1, -1]] @ b
    assert abs(abs(z[0, 0]) ** 2 - clock["N"]["lowest_weight"] / h.s.UNIT) < 1e-9
    return dict(
        **chart,
        sign_action_sha256=sha256(old).hexdigest(),
        unit=a.UNIT,
        held_layers=list(map(list, h.m.LAYERS)),
        counts=[4 * i for i in STOPS],
        biases=a.record(BIAS),
        first=a.record(rates),
        joint=joint,
        coarse=coarse,
        matched_end=a.record(raw[3][:, :, target].sum(2)),
        line=dict(
            scale=scale,
            yes=a.record(0.5 + np.stack((z.real, z.imag), axis=-1) / (36 * scale)),
        ),
    )


verify = h.s.replay("joint", "coarse", "first", "matched_end", "line")
if __name__ == "__main__":
    h.s.p.e.cli(read, __file__, verify=verify)
