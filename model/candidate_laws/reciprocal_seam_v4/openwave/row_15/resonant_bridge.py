"""Two stationary triples, a phase coincidence and one terminal bridge comparison."""

from hashlib import sha256
import json
from pathlib import Path

import numpy as np
from scipy.linalg import expm

from ...dynamics import RATE, Sector
from ..row_13 import fragment_meter as f

ENDS = ("0.97290280", "0.97290282")
EDGES = ((4, 5), (4, 3), (1, 0), (1, 2), (2, 3))


def apparatus():
    half = Sector(((0, 2), (0, 1)), {0: 5, 1: 4, 2: 0}, (0, -3))
    full = Sector(EDGES, dict(enumerate((0, 5, 4, 4, 5, 0))), (0, -3, 0, -3, 0))
    assert full.exterior == (0, 0, -3, -3, 0, 0)
    assert full.layers == ((0, 2), (1, 3), (4,))
    return half, full


def modes(s, d):
    """Three visits. Retain the isolated electric wait at the last one."""
    u = np.eye(6)
    for group in (*s.layers, ()):
        u = expm(-1j * d * s._generator(group)) @ u
    z, v = np.linalg.eig(u)
    q = -np.angle(z) % (2 * np.pi)
    order = q.argsort()
    q, v = q[order], v[:, order]
    assert min(abs(v[0])) > 0.01
    v *= v[0].conj() / abs(v[0])
    return q, v


def pair(half, full, d):
    q, v = modes(half, d)
    x = np.zeros((90, 2), complex)
    for i, a in enumerate(half.words):
        for j, b in enumerate(half.words):
            ix = full.words.index((a[2], a[0], a[1], b[1], b[0], b[2]))
            assert full.fluxes[ix][-1] == 0
            x[ix] = v[i, [0, 5]] * v[j, [0, 5]]
    return q, x


def compare(half, full, d):
    q, x = pair(half, full, d)
    off = np.vdot(x[:, 0], x[full.swaps[4], 1])
    return dict(
        lines=q.tolist(), detuning=float(q[-1] - q[0] - np.pi), swap=float(abs(off))
    )


def detector(half, full):
    """Use all four phase settings on the unit-clock law. Keep every trial."""
    _, x = pair(half, full, 1)
    arms = np.array([full.evolve(3, col) for col in x.T]).T

    def odd(v):
        return float(np.linalg.norm(v - v[full.swaps[4]]) ** 2 / 4)

    even_mix = sum(odd(v) for v in arms.T) / 2
    readings = [
        odd((arms[:, 0] + z * arms[:, 1]) / np.sqrt(2)) for z in (1, -1, 1j, -1j)
    ]
    return dict(
        odd=readings,
        marked=even_mix,
        transition=float(abs(np.vdot(x[:, 0], arms[:, 1])) ** 2),
    )


def read(mounted=False):
    chart = f.e.m.route(12, mounted)
    raw = Path(f.__file__).with_suffix(".json").read_bytes()
    ref = json.loads(raw)
    assert all(ref[k] == v for k, v in chart.items())
    assert ref["manifest"] == f.e.m.source(mounted)[0]["manifest_sha256"]
    priorities = chart["priorities"][:5]
    assert tuple(np.argsort(priorities)) == tuple(min(edge) for edge in EDGES)
    assert RATE == np.pi / 4
    half, full = apparatus()
    return dict(
        holders=chart["holders"][:6],
        priorities=priorities,
        manifest=ref["manifest"],
        fragment_sha256=sha256(raw).hexdigest(),
        bracket={t: compare(half, full, float(t)) for t in ENDS},
        native=dict(**compare(half, full, 1), **detector(half, full)),
    )


if __name__ == "__main__":
    f.e.cli(read, __file__)
