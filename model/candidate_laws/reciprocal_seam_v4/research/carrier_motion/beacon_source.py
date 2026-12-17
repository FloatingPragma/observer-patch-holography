"""A neutral four-holder release at the live aperture of the Level 202 survey."""

import argparse
import json

import numpy as np

from ...openwave.row_27 import aperture_clock as ap
from ...openwave.row_27 import fork_light as fork
from . import ruler_source, slice
from .registration import HERE, digest

FILE = HERE / "beacon_source.json"
LABELS = "PKVW"
NAMES = dict(
    zip("PKVWHR", [fork.P, 1549354419, 1549354372, 1549354392, ap.H, ap.R], strict=True)
)
TAPS = {"H": 2, "R": 10}
PINS = (
    "49bedf60169f18865db25bdab17ecd06cf64db040fa2f2fb92fcfb32adc1c23c",
    "7aabcc0ec116a44b31d847f0293fe277c86e2a80c0d08ec2f7eb06bb1a4303af",
)


def chart():
    assert (digest(fork.OUT), digest(ap.OUT)) == PINS
    f, a = [json.loads(p.read_bytes()) for p in [fork.OUT, ap.OUT]]
    assert f["manifest_sha256"] == a["manifest_sha256"] == slice.MANIFEST
    return fork.cached(f["ports"] | a["extra_ports"])


def geometry():
    """Closed faces needed to compute the first two local field readings."""
    lookup = chart()
    ports = [(fork.P, k) for k in (0, 2, 8)] + [(NAMES[l], p) for l, p in TAPS.items()]
    faces = []
    idx = {}

    def back(d):
        a, k = d
        b, live = lookup(a)[k]
        q = fork.OTHER[k]
        assert lookup(b)[q] == (a, live)
        return b, q

    for d in ports:
        assert lookup(d[0])[d[1]][1]
        for e in (d, back(d)):
            if e not in idx:
                cell = fork.cells(lookup, e)
                assert not set(idx) & cell
                idx.update(dict.fromkeys(cell, len(faces)))
                faces.append(cell)
    assert len(faces) == 7
    assert (
        len(
            {a for l, p in TAPS.items() for a in (NAMES[l], lookup(NAMES[l])[p][0])}
            | set(NAMES.values()) - {ap.H, ap.R}
        )
        == 8
    )
    lap = np.zeros((7, 7), int)
    for d, i in idx.items():
        j = idx.get(back(d))
        if i != j:
            assert lookup(d[0])[d[1]][1]
            lap[i, i] += 1
            if j is not None:
                lap[i, j] -= 1
    assert np.array_equal(lap, lap.T)
    eye = np.eye(7, dtype=int)
    bank = np.stack([eye[idx[d]] - eye[idx[back(d)]] for d in ports])
    assert not bank[:3].sum(axis=0).any() and not (bank[:3] @ bank[3:].T).any()
    return {
        "weights": [len(t) // 6 for t in faces],
        "incidence": bank.tolist(),
        "laplacian": lap.tolist(),
    }, sorted({a for a, _ in idx} | {back(d)[0] for d in idx})


def check(data):
    survey = ruler_source.read()
    for k in ("release", "run", "seed", "manifest_sha256", "files_sha256"):
        assert data[k] == survey[k]
    assert data["names"] == NAMES and data["source_pins"] == list(PINS)
    assert data["field"] == geometry()[0] and data["receivers"] == TAPS
    assert data["links"] == [["K", 0, 3, 1, 1], ["V", 2, 1, 4, 4], ["W", 8, 10, 5, 5]]
    for l, p, q, t, u in data["links"]:
        assert chart()(fork.P)[p] == (NAMES[l], True) and chart()(NAMES[l])[q] == (
            fork.P,
            True,
        )
        assert t == u > 0
    return data


def read():
    return check(json.loads(FILE.read_bytes()))


def extract():
    src, keys, _, _, _, _, adj, back, ports, votes, rows = slice.read_inputs(slice.BASE)
    actual = fork.mounted()
    field, owners = geometry()
    port = chart()
    for a in owners:
        assert actual(a) == port(a)

    def end(a, j):
        return int(rows[a, 8 + 2 * j]) + 256 * int(rows[a, 9 + 2 * j])

    x = int(np.searchsorted(keys, fork.P))
    links = []
    for l in LABELS[1:]:
        y = int(np.searchsorted(keys, NAMES[l]))
        (j,) = map(int, np.where(adj[x] == y)[0])
        k = int(back[x, j])
        assert (
            keys[x] == fork.P
            and keys[y] == NAMES[l]
            and adj[y, k] == x
            and back[y, k] == j
        )
        assert (int(votes[x]) >> j) & (int(votes[y]) >> k) & 1
        links.append([l, int(ports[x, j]), int(ports[y, k]), end(x, j), end(y, k)])
    data = {
        k: src[k] for k in ("release", "run", "seed", "manifest_sha256", "files_sha256")
    }
    return check(
        {
            **data,
            "names": NAMES,
            "receivers": TAPS,
            "links": links,
            "field": field,
            "source_pins": list(PINS),
        }
    )


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--verify", action="store_true")
    if cli.parse_args().verify:
        assert extract() == read()
    else:
        print(json.dumps(extract(), indent=1))
