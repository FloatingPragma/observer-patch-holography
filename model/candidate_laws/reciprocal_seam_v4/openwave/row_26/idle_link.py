"""A spatial electric phase comparison on the common face of the five-holder source."""

from hashlib import sha256
import json
from pathlib import Path

import numpy as np
from scipy.linalg import expm

from ...dynamics import Sector
from . import contact_clock, junction, stationary_pair

OUT = Path(__file__).with_suffix(".json")
UNIT = 10**11
SITES = junction.HOLDERS
ORDER = [0, 2, 4, 1, 3]
EDGES = [tuple(SITES[j] for j in junction.EDGES[k]) for k in ORDER]
FIELD = [4, -1, 6, 2, 3]


def chart():
    data = junction.chart()
    expected = [list(edges) for edges in EDGES]
    assert [data["edges"][k] for k in ORDER] == expected
    assert [data["priorities"][k] for k in ORDER] == [1, 2, 3, 21, 24]
    original = junction.relays.preparation(4)
    assert original["positive"] == sorted(SITES[:-1] + (288,))
    phi = junction.relays.POTENTIAL[4]
    assert [phi[i] - phi[j] for i, j in EDGES] == FIELD
    return dict(original=original, extended_edges=expected, fields=FIELD)


def preparations():
    ref, _, _, _ = contact_clock.prepare()
    psi, erased = stationary_pair.launch()
    return dict(reference=ref, psi=psi, erased=erased)


def sector(word):
    return Sector(EDGES, dict(zip(SITES, word, strict=True)), FIELD)


def crossing():
    """Native isolated 291–290 turn on the two alternatives, vacancy at 291 first."""
    return expm(
        -1j * (np.diag([1, 4]) / 108 + np.pi / 4 * np.array([[1, -1], [-1, 1]]))
    )


def fringe(rates):
    return (rates[..., 0] - rates[..., 1] + 1j * (rates[..., 2] - rates[..., 3])) / 2


def probe(cases, extra=0.0):
    """Four terminal ray hits per contact. No mark in flight."""
    bank = {
        tuple(1 + k for k in w) + (0,): i for i, w in enumerate(np.ndindex((3,) * 5))
    }
    seen = set()
    visits = np.zeros((len(cases), 2, 2, 4))
    sharp = np.zeros((len(cases), 5))
    for word in bank:
        if word in seen:
            continue
        s = sector(word)
        assert s.layers == ((0, 3), (1, 4), (2,))
        offsets = [s.owners.index(j) for j in SITES]
        labels = np.array(s.words)[:, offsets]
        seen.update(map(tuple, labels))
        start = np.flatnonzero(labels[:, 5] == 0)
        ids = [bank[tuple(labels[k])] for k in start]
        pos0, pos1 = labels[:, 0] == 0, labels[:, 1] == 0
        e01, e12 = np.array(s.fluxes)[:, 3:].T
        assert np.array_equal(e01, 2 - pos0) and np.array_equal(e12, 3 - (pos0 | pos1))
        a, b, c = [expm(-1j * s._generator(m)) for m in s.layers]
        step = c @ b @ a
        at5 = b @ a @ step[:, start]
        at7 = a @ c @ at5
        at8 = b @ at7
        # Extra outer-link phase in a separate control only.
        at9 = np.exp(1j * extra * pos0)[:, None] * (c @ at8)
        for row, readings, rho in zip(sharp, visits, cases.values(), strict=True):
            local = rho[np.ix_(ids, ids)]

            def rate(v):
                return np.vdot(v, v @ local).real

            row += [
                rate(at5[pos1]),
                rate(at7[pos0]),
                rate(at9[pos0]),
                rate(at9[pos1]),
                rate(a[pos0] @ at9),
            ]
            for stop, v in enumerate((at8, at9)):
                for link, left in enumerate((pos0, pos1)):
                    right = s.swaps[3 + link][left]
                    assert all(labels[right, link + 1] == 0)
                    readings[stop, link] += [
                        rate(v[left] + w.conjugate() * v[right]) / 2
                        for w in (1, -1, -1j, 1j)
                    ]
    assert len(seen) == 1458
    return sharp, visits


def pack(v):
    return np.rint(UNIT * v).astype(np.int64).tolist()


def read():
    sources = preparations()
    sharp, visits = probe(sources)
    control, changed = probe({"psi": sources["psi"]}, extra=0.01)
    rows = {}
    for key, x, y in zip(sources, sharp, visits, strict=True):
        rows[key] = dict(sharp=pack(x), hits=pack(y))
    return dict(
        chart=chart(),
        inputs={
            p.name: sha256(p.read_bytes()).hexdigest()
            for p in (contact_clock.OUT, stationary_pair.OUT)
        },
        unit=UNIT,
        vacancy_tests=[[290, 5], [291, 7], [291, 9], [290, 9], [291, 10]],
        stops=[8, 9],
        pairs=[[291, 290], [290, 481]],
        rays=["1", "-1", "-i", "i"],
        trials=rows,
        control_extra_psi_01=dict(
            radians=0.01, sharp=pack(control[0]), hits=pack(changed[0])
        ),
        proper_distance=None,
    )


if __name__ == "__main__":
    print(json.dumps(read(), indent=2, allow_nan=False))
