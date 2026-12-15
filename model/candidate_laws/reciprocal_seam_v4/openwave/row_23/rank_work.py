"""One detector for two opposite electric increments, and its blind control."""

from hashlib import sha256
import json
from pathlib import Path

import numpy as np
from scipy.linalg import expm

from . import pair_kick as p

OUT = Path(__file__).with_suffix(".json")


def detector(cut):
    return p.Sector([(0, 1)], {0: 5, 1: 0}, [cut])


def blank(cut):
    d = detector(cut)
    a, b = d.evolve(1)
    return [abs(b) ** 2, abs(a - b) ** 2 / 2, abs(d.evolve(2)[1]) ** 2]


def incoming(s, pairs, base, pitches):
    def half(k):
        return np.kron(
            np.exp(1j * (k + np.pi) * np.arange(-1, 2)), p.c.modes(base, k)[:, 0]
        ) / np.sqrt(3)

    a, b = map(half, pitches)
    x = np.array([a[i] * b[j - 6] if i < 6 <= j else 0j for i, j in pairs])
    return s.evolve(3, x)


def pulse(s, pairs, reflect):
    """Permutation of joint inputs, with detector index changing fastest."""
    link = s.edges.index(p.EDGES[5])
    out = []
    for i, (a, b) in enumerate(pairs):
        for r in (0, 1):
            if (a in (5, 6)) == (b in (5, 6)):
                out.append(2 * i + r)
            else:
                site = a if a in (5, 6) else b
                target = int(s.fluxes[i][link] != 0) if reflect else site - 5
                nxt = i if r == target else s.swaps[link, i]
                out.append(2 * nxt + target)
    return np.array(out)


def report(s, pairs, x):
    link = s.edges.index(p.EDGES[5])
    cut = np.array(s.fluxes)[:, link]

    def read(v):
        return [
            np.sum(abs(v) ** 2 * (cut**2)[:, None]),
            np.sum(abs(v - v[s.swaps[link]]) ** 2) / 4,
            np.sum(abs(v[:, 1]) ** 2),
            np.sum(abs(v[:, 0] - v[:, 1]) ** 2) / 2,
        ]

    y = np.kron(x, [1, 0])
    h = s._generator(s.layers[1])
    step = expm(-1j * h)
    drift = expm(-1j * (h + np.diag(cut**2 / 432)))
    visits = [read(y.reshape(-1, 2))]
    for reflect in (True, False):
        z = y[pulse(s, pairs, reflect)].reshape(-1, 2)
        visits.extend([read(z), read(step @ z), read(drift @ z)])
    return visits


def read():
    links = p.c.waves.wiring(False)
    base = p.c.guide(links, -1, [0] * 9)[:2]
    s, pairs, _ = p.guide(links, 0)
    cases = []
    for trial in json.loads(p.OUT.read_bytes())["cases"][0]["launches"]:
        pitches = trial["pitches"]
        cases.append(
            dict(
                pitches=pitches,
                readings=report(s, pairs, incoming(s, pairs, base, pitches)),
            )
        )
    return dict(
        manifest_sha256=p.c.waves.step.PIN,
        source_sha256=sha256(p.OUT.read_bytes()).hexdigest(),
        blanks=[blank(cut) for cut in (0, 1, -2)],
        cases=cases,
    )


if __name__ == "__main__":
    print(json.dumps(read(), indent=2, allow_nan=False))
