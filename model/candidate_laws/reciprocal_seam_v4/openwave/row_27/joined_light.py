"""Electric handoff of the joined tree and its independently signed pilots."""

from collections import Counter
import json
from pathlib import Path

import sympy as sp

from ...dynamics import Sector
from ..row_26.joined_probes import EDGES, FLUX, LABELS
from . import aperture_delay as d
from . import fork_light as f

OUT = Path(__file__).with_suffix(".json")
NAMES = dict(zip("ABCDEFG", f.FORK, strict=True)) | {"H": d.H, "I": 1549354418}
PORTS = {"P0": (f.P, 0), "P2": (f.P, 2), "P8": (f.P, 8), "R10": (d.a.R, 10)}


def chart():
    (bank, weight, lap), read = d.field()
    # The first seven faces of aperture_clock.chart, in order U,C,F,X,Y,Z,W.
    seeds = [(d.H, 8), (f.G, 1), (f.G, 3), (f.P, 8), (f.P, 0), (d.a.R, 10)]
    seeds.append((read(d.a.R)[10][0], f.OTHER[10]))
    rank = {}
    for k, seed in enumerate(seeds):
        face = f.cells(read, seed)
        assert not rank.keys() & face
        rank.update(dict.fromkeys(face, k))
        assert weight[k, k] * len(face) == 2

    def col(a, p):
        b, live = read(a)[p]
        assert live and read(b)[f.OTHER[p]] == (a, True)
        i, j = rank[a, p], rank[b, f.OTHER[p]]
        one = sp.eye(lap.rows)
        return one[:, i] - one[:, j]

    source = col(f.G, 3)
    remote = {name: col(*entry) for name, entry in PORTS.items()}
    assert source == bank[:, 0] + bank[:, 1]
    assert remote["P8"] == bank[:, 2] and remote["R10"] == bank[:, 3]
    columns = []
    for first, last in EDGES:
        a, b = NAMES[first], NAMES[last]
        (p,) = [p for p, slot in read(a).items() if slot == (b, True)]
        columns.append(col(a, p))
    return weight, lap, source, remote, sp.Matrix.hstack(*columns), bank[:, 0]


def groups(incidence, source):
    # Every colour has the same charge. Enumerate the full charge support.
    labels = {NAMES[k]: 5 if k in "DC" else 1 for k in LABELS}
    sec = Sector([(NAMES[a], NAMES[b]) for a, b in EDGES], labels, FLUX)
    assert not any(sec.exterior)
    ans = {}
    for word, field in zip(sec.words, sec.fluxes, strict=True):
        lowers = "".join(k for k in LABELS if word[sec.owners.index(NAMES[k])] == 5)
        t = int("H" in lowers) - int("I" in lowers)
        assert incidence * (sp.Matrix(field) - sp.Matrix(FLUX)) == 4 * t * source
        ans[lowers] = t
    assert Counter(ans.values()) == {1: 6, -1: 6, 0: 16}
    return dict(sorted(ans.items()))


def propagate(weight, lap, source, t, pilot, steps, mirror=None, gain=1):
    """Potential changes; use closed leading paths only."""
    p = pilot
    q = 0 * source
    out = []
    for _ in range(steps):
        p = p - (4 * t * source + lap * q) / 3
        q = q + weight * p
        out.append(q)
        if mirror is not None:
            p = p + gain * mirror * (mirror.T * q)[0]
    return sp.Matrix.hstack(*out)


def moments(mean, second):
    return -9 * mean / 4, 81 * second / 16


def report():
    w, lap, s, arms, inc, alt = chart()
    labels = groups(inc, s)
    rows = {}
    for key, r in arms.items():
        n = {"P0": 1, "P2": 1, "P8": 2, "R10": 3}[key]

        def read(t, p):
            return r.T * propagate(w, lap, s, t, p, n)

        def echo(t, p):
            on = propagate(w, lap, s, t, p, 2 * n, r)
            off = propagate(w, lap, s, t, p, 2 * n)
            return s.T * (on - off)

        def odd(op, t):
            return (op(t, s) - op(t, -s)) / 2

        lead = odd(read, 0)
        back = odd(echo, 0)
        assert list(lead)[:-1] == [0] * (n - 1) and lead[-1] != 0
        assert list(back) == [0] * (2 * n - 1) + [lead[-1] ** 2]
        for t in (-1, 0, 1):
            assert odd(read, t) == lead and odd(echo, t) == back
            assert read(t, 0 * s) == -4 * t * lead / 3
        rows[key] = dict(
            receiver=PORTS[key],
            write=n,
            passive_per_T=-4 * lead[-1] / 3,
            pilot=lead[-1],
            echo_write=2 * n,
            echo=back[-1],
            alternate=read(0, alt)[-1],
        )
    return dict(manifest_sha256=f.MANIFEST, labels=labels, ports=rows)


if __name__ == "__main__":
    OUT.write_text(json.dumps(report(), indent=2, default=str) + "\n")
