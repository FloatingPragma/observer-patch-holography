"""A freely exchanged, electrically distinct mark, seen by D and H on two visits."""

from collections import defaultdict
from functools import cache
from itertools import product
import json
from pathlib import Path

import numpy as np

from ...dynamics import Sector
from ..row_26 import seven_registration as reg
from . import aperture_delay as optics

OUT = Path(__file__).with_suffix(".json")
HOMES = dict(
    zip(
        "ABCDEFGHIWVPX",
        [*reg.KEYS, optics.H, 1549354418, 1549354419, optics.V, optics.f.P, 1549365832],
        strict=True,
    )
)
ROUTE = "DG GH GI DC DE DG GH".split()
SITES = "DGHICE"


def launch(k, j):
    if k not in (0, 1, 4):
        raise ValueError(k)
    flux = dict(
        DG=6 - k,
        DC=-4,
        DE=-1,
        CB=-3,
        BA=-1,
        BF=-1,
        GH=j,
        GI=7 - k - j,
        HV=1 + j,
        IW=8 - k - j,
        WP=4 - j + int(k == 0),
        PV=1 - j + int(k == 0),
        XV=int(k != 0),
    )
    charge = dict.fromkeys(HOMES, 1)
    charge.update(D=1 - k, W=0 if k == 4 else -3, P=-3, V=-3, X=int(k != 0))
    div = dict.fromkeys(HOMES, 0)
    for (x, y), f in flux.items():
        div[x] += f
        div[y] -= f
    assert div == charge
    return flux


@cache
def gate(a, b, f):
    """One registered comparison, on a sharp input in outward orientation."""
    sector = Sector([(0, 1)], {0: a, 1: b}, [f])
    return tuple(zip(sector.words, sector.evolve(1), strict=True))


def path(k, j, h, spectators, monitor, which=None):
    """Trace out A, B and F. One possible common colour basis, all outcomes retained."""
    mark = {1: 4, 4: 5}[k]
    fields = launch(k, j)
    # List every link crossed on the way to a given holder. These alone
    # acquire +k, regardless of earlier retracing.
    routes = [(), ("DG",), ("DG", "GH"), ("DG", "GI"), ("DC",), ("DE",)]
    states = {(mark, 1, h, *spectators): 1}
    early = 0
    weight = 1
    for n, edge in enumerate(ROUTE, 1):
        a, b = map(SITES.index, edge)
        nxt = defaultdict(complex)
        for word, z in states.items():
            moved = routes[word.index(mark)]
            field = fields[edge] + k * (edge in moved)
            # Count every link's price once. Drop only the constant idle baseline.
            idle = sum(k * (2 * fields[e] + k) for e in moved if e != edge)
            amp = z * np.exp(-1j * idle / 108)
            for (x, y), v in gate(word[a], word[b], field):
                out = list(word)
                out[a], out[b] = x, y
                nxt[tuple(out)] += amp * v
        states = nxt
        if n == 1:
            g1 = sum(abs(z) ** 2 for word, z in states.items() if word[1] == mark)
            if which is not None:
                states = {
                    word: z for word, z in states.items() if (word[1] == mark) == which
                }
                weight = sum(abs(z) ** 2 for z in states.values())
                g1 = weight if which else 0
        if n == 2:
            early = sum(abs(z) ** 2 for word, z in states.items() if word[2] == mark)
            if monitor:
                states = {word: z for word, z in states.items() if word[2] != mark}
        if n == 6:
            d6 = sum(abs(z) ** 2 for word, z in states.items() if word[0] == mark)
    late = sum(abs(z) ** 2 for word, z in states.items() if word[2] == mark)
    assert (
        abs(sum(abs(z) ** 2 for z in states.values()) + early * monitor - weight)
        < 1e-13
    )
    return np.array([g1, early, d6, late])


def panel(k, j):
    arms = []
    for h in (1, 2):
        trials = list(product((1, 2, 3), repeat=3))
        free, recorded = [
            np.mean([path(k, j, h, t, m) for t in trials], axis=0)
            for m in (False, True)
        ]
        assert np.allclose(free[:3], recorded[:3], atol=1e-14, rtol=0)
        arms.append(np.append(free, recorded[3]))
    out = []
    for w in (1 / 3, 2 / 3, 1):
        g, early, ret, late, new = (1 - w) * arms[0] + w * arms[1]
        out.append(
            dict(
                w=w,
                G1=g,
                H2=early,
                D6=ret,
                H7_free=late,
                H7_first=new,
                neither=1 - early - new,
                mean_if_seen=(2 * early + 7 * new) / (early + new),
            )
        )
    return dict(k=k, j=j, flux=launch(k, j), readings=out)


def run():
    archive = json.loads(reg.OUT.read_bytes())
    reg.verify(archive)
    _, read = optics.field()
    for a, b in launch(1, 0):
        assert (HOMES[b], True) in read(HOMES[a]).values()
    return dict(
        manifest_sha256=reg.DIGEST,
        homes=HOMES,
        arms=[panel(k, j) for k in (1, 4) for j in (0, 7 - k)],
    )


if __name__ == "__main__":
    print(json.dumps(run(), indent=2, allow_nan=False))
