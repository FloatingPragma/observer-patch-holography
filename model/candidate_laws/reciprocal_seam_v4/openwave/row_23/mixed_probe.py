"""Two admitted colours on one guide. Recover the on-shell contact from local signs."""

import json
from math import sqrt
from pathlib import Path

import numpy as np

from ...dynamics import RATE, Sector
from ..row_28.guide_current import geometry

OUT = Path(__file__).with_suffix(".json")
N, TAP = geometry(4)
MODES = (2, 1.5, 3)
A, B = (1 - 1j) / 2, (1 + 1j) / 2


def spin(x):
    return (2 * x * x - 1 + 2j * x) / (2 * x * x + 2 * x + 1)


def wave(x):
    u = spin(x)
    sites = np.arange(N)
    return (u / u.conjugate()) ** (sites // 2 - TAP // 2) * u ** (sites % 2)


def words(double):
    edges = [(i, i + 1) for parity in (0, 1) for i in range(parity, N - 1, 2)]
    marks = {0: 2, 1: 3} if double else {0: 2}
    s = Sector(edges, dict.fromkeys(range(N), 1) | marks, [0] * (N - 1))
    if s.electric.any() or RATE != np.pi / 4:
        raise ValueError("require zero internal flux and the registered turn")
    return s


def send(sector, initial, phase=1):
    """First write, first and third sweeps, including a two-mark-only changed-law control."""
    v = initial / np.linalg.norm(initial)
    out = [v]
    words = np.array(sector.words)
    for t in range(6):
        for k in sector.layers[t % 2]:
            v = A * v + B * v[sector.swaps[k]]
            if phase != 1:
                i, j = sector.edges[k]
                v[(words[:, i] > 1) & (words[:, j] > 1)] *= phase
        if t in (0, 1, 5):
            out.append(v)
    return np.stack(out)


def signals(one, two, x, phase=1, symmetry=1):
    """X+iY mean on a coherent blank/launch, or its product with the right X."""
    a = np.array([w.index(2) for w in one.words])
    b, c = np.array([[w.index(j) for w in two.words] for j in (2, 3)])
    left, right = np.minimum(b, c), np.maximum(b, c)
    picked = (b == TAP) & (c == TAP + 1)
    pilots = []
    both = []
    for k in (x, -x):
        f, g = wave(k), wave(-k)
        single = send(one, f[a])
        pilots.append(single[:, np.argsort(a)][:, TAP : TAP + 3])
        initial = np.where(b < c, 1, symmetry) * f[left] * g[right]
        pair = send(two, initial, phase)
        both.append(pair[[0, 2, 3]][:, picked].ravel())
    return np.array(pilots), np.array(both)


def read(pilots, both, slot):
    branch = 2 * slot - 1
    waves = pilots[:, 0, :]
    eigen = pilots[:, 2, 0] / waves[:, 0]
    q = (eigen[0] * eigen[1]) ** branch
    ratio = waves[:, 1] / waves[:, 0]
    delta = both[:, slot] / both[:, 0] - q
    scatter = -(ratio[1] / ratio[0]) * delta[0] / delta[1]
    frequency = -np.angle(eigen[0])
    separation = sqrt(2 / np.tan(frequency / 2))
    return scatter, separation, abs(delta[1])


def measured_contact(pilots, scatter):
    left, right = (pilots[:, 1, :2] / pilots[:, 0, :2]).T
    spinors = pilots[:, 0, 1] / pilots[:, 0, 0]
    u = scatter * spinors[0] / spinors[1]
    return (left[0] * right[1] + u * left[1] * right[0]) / (1 + u)


def pack(x):
    return np.stack([np.real(x), np.imag(x)], axis=-1).round(13).tolist()


def report():
    one, two = words(False), words(True)
    result = []
    for x in MODES:
        for name, phase, symmetry in (
            ("symmetric", 1, 1),
            ("antisymmetric", 1, -1),
            ("contact_sign", -1, 1),
        ):
            pilot, pair = signals(one, two, x, phase, symmetry)
            scatter, d, min_response = read(pilot, pair, 1)
            held = read(pilot, pair, 2)[0]
            z = measured_contact(pilot, scatter)
            coupling = (
                None
                if abs(1 + scatter) < 1e-9
                else pack(-1j * d * (1 - scatter) / (1 + scatter))
            )
            result.append(
                dict(
                    setting=x,
                    branch=name,
                    one=pack(pilot),
                    pair=pack(pair),
                    pitch=float(np.angle(pilot[0, 0, 2] / pilot[0, 0, 0])),
                    separation=d,
                    denominator=float(min_response),
                    scatter=pack(scatter),
                    held=pack(held),
                    coupling=coupling,
                    contact=pack(z),
                )
            )
    return dict(
        scope="One prepared 24-site guide. Colour exchange. No charged threshold.",
        centre=TAP,
        pilot_writes=[0, 1, 2, 6],
        pair_writes=[0, 2, 6],
        quadratures=["X", "Y"],
        trials=result,
    )


if __name__ == "__main__":
    print(json.dumps(report(), indent=2, allow_nan=False))
