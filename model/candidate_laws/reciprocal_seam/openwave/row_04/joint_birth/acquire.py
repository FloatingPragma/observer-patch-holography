"""One ordinary split. Compare a terminal address test with distant electric reports."""

import argparse
from hashlib import sha256
import json
from pathlib import Path

import networkx as nx
import numpy as np
import sympy as sp

from ....electric import repair_terms
from ..charge_release import acquire as preparation

HERE = Path(__file__).resolve().parent
PULSE = HERE.parents[1] / "row_23/pulse_scale/comparison.json"
WAITS = (
    1,
    2,
    3,
    4,
    5,
    6,
    7,
    8,
    9,
    10,
    12,
    13,
    15,
    17,
    21,
    32,
    100,
    150,
    151,
    1024,
    262144,
)


def source_gradient(f, meta):
    incidence = sp.zeros(80, len(f.edges))
    for i, (u, v) in enumerate(f.edges):
        incidence[u, i] = 1
        incidence[v, i] = -1
    charges = sp.zeros(80, 1)
    for v in [1, 10, 25]:
        charges[v] = -3
    for v in meta["extra"]:
        charges[v] = 1
    b = incidence[1:, :]
    e = b.T * (b * b.T).inv() * charges[1:, :]
    assert incidence * e == charges
    return e[meta["pairs"][0]["seam"]]


def receiver(f, j):
    dist = nx.multi_source_dijkstra_path_length(
        nx.Graph(f.edges), list(f.edges[j]), weight=None
    )
    lengths = [min(dist[u], dist[v]) for u, v in f.edges]
    (h,) = np.flatnonzero(np.array(lengths) == max(lengths))
    assert list(f.edges[h]) == [54, 55] and lengths[h] == 10
    K = (f.c / f.area) @ f.c.T / 9
    ids = np.flatnonzero(abs(K[h]) > 1e-13)
    assert min(lengths[i] for i in ids) == 8 and K[h, j] == 0
    # Unit sharp electric impulse, first two increments, no optical model.
    e = np.eye(len(f.edges))[h]
    flux = np.zeros(len(f.area))
    increments = []
    for _ in range(2):
        flux -= f.c.T @ e / 3
        change = f.c @ (flux / f.area) / 3
        increments.append(float(change[h]))
        e += change
    row = f.field[h]
    centre = row - K[h] @ f.field / 2
    np.testing.assert_allclose(centre, row * f.phase.real, atol=1e-13)
    # Each row multiplies a, plus its complex conjugate multiplying a†.
    fields = np.stack((row * f.phase.conj(), row * f.phase, centre, 1.4 * row - centre))
    return fields, dict(
        pair=list(map(int, f.edges[h])),
        distance=lengths[h],
        contacts=[list(map(int, f.edges[i])) for i in ids],
        half_response=(K[h, ids] / 2).round(13).tolist(),
        increments=np.round(increments, 13).tolist(),
    )


def measures(fields, d, phase):
    # Z reads the sharp charge, X and Y compare both blank contrasts.
    u = fields @ d
    vacuum = np.sum(abs(fields) ** 2, axis=1)
    m = u.real
    z = phase * np.exp(-np.vdot(d, d).real / 2)
    for bank in ("ordinary", "marked", "shuffled"):
        fringe = 0j if bank == "marked" else z
        sign = fringe * (m if bank == "shuffled" else u)
        second = vacuum + 2 * m * m
        yield (
            bank,
            dict(
                p1=0.5,
                blank=np.round(
                    [(1 + fringe.real) / 2, (1 + fringe.imag) / 2], 11
                ).tolist(),
                mean=m.round(11).tolist(),
                square=second.round(11).tolist(),
                stay_square=((second if bank == "shuffled" else vacuum) / 2)
                .round(11)
                .tolist(),
                x=sign.real.round(11).tolist(),
                y=sign.imag.round(11).tolist(),
            ),
        )


def run(archive):
    f, _, _, meta = preparation.source(preparation.native.MANIFEST if archive else None)
    j = meta["pairs"][0]["seam"]
    assert list(f.edges[j]) == [1, 3]
    assert (
        sorted(
            (t.left, t.right, t.flux, int(t.amplitude * 2)) for t in repair_terms(6, 0)
        )
        == [(4, 5, 3, 1)] * 2 + [(5, 4, 0, -1)] * 2
    )
    assert [(a, b) for a, b in f.edges if {a, b} == {1, 3}] == [(1, 3)]
    fields, reader = receiver(f, j)
    # Two prepared lower singles replace the other doubles. No vacancy there.
    gradient = source_gradient(f, meta)
    alpha = 3 * f.write[:, j]
    static = (
        9 * (1 - 2 * np.real(f.field[j] @ f.write[:, j])) + 6 * float(gradient)
    ) / 108
    banks = {k: {} for k in ("ordinary", "marked", "shuffled")}
    for n in WAITS:
        rot = f.phase**n
        phase = np.exp(1j * (-n * static + np.dot(abs(alpha) ** 2, rot.imag)))
        for key, record in measures(fields, (rot - 1) * alpha, phase):
            banks[key][str(n)] = record
    cal = json.loads(PULSE.read_text())
    assert cal["manifest_sha256"] == meta["manifest_sha256"]
    return dict(
        **{
            k: meta[k]
            for k in (
                "release",
                "seed",
                "manifest_sha256",
                "run_index_sha256",
                "archive_sha256",
                "extra",
            )
        },
        pulse_sha256=sha256(PULSE.read_bytes()).hexdigest(),
        scale=cal["banks"]["registered"]["scale"],
        scale_error=cal["banks"]["registered"]["error"],
        gradient=str(gradient),
        source=[1, 3],
        lower=[10, 25],
        reader=reader,
        settings=["earlier", "later", "centre", "weighted"],
        banks=banks,
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--archive", action="store_true")
    p.add_argument("--write", action="store_true")
    args = p.parse_args()
    data = run(args.archive)
    path = HERE / "readings.json"
    if args.write:
        path.write_text(json.dumps(data, indent=2) + "\n")
    else:
        assert data == json.loads(path.read_text())
