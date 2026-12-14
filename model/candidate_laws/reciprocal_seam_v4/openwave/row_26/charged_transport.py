"""When one extra colour defeats a local conserved comparison on five holders."""

from hashlib import sha256
from itertools import pairwise
import json
from pathlib import Path

import numpy as np
from scipy.linalg import expm

from . import source_transport as base

OUT = Path(__file__).with_suffix(".json")
# Coordinates in the tagged word list. Selection by pivoted QR on odd powers.
PAIRS = [
    (19, 2),
    (17, 16),
    (8, 19),
    (5, 14),
    (15, 13),
    (18, 0),
    (19, 7),
    (9, 14),
    (19, 5),
    (11, 2),
    (10, 13),
    (17, 2),
    (6, 5),
    (1, 14),
    (13, 10),
    (16, 9),
    (1, 18),
    (6, 1),
    (17, 15),
]
POWERS = range(1, 38, 2)


def guide(tag=False, marker=0):
    chart = base.src.shared_relays.preparation(4)
    path = chart["holders"]
    links = list(pairwise(path))
    order = sorted(range(4), key=chart["priorities"].__getitem__)
    labels = dict.fromkeys(path, 1)
    labels[483] = marker
    if tag:
        labels[291] = 3
    sector = base.src.shared_relays.Sector(
        [links[k] for k in order], labels, [chart["field"][k] for k in order]
    )
    words = np.array(sector.words)[:, [sector.owners.index(j) for j in path]]
    if not tag:
        perm = np.argsort(np.argmax(words == marker, axis=1))
    else:
        perm = np.arange(len(words))
    index = np.ix_(perm, perm)
    floor = float(min(sector.electric))
    a, b = (
        expm(-1j * sector._generator(layer))[index] * np.exp(1j * floor)
        for layer in sector.layers
    )
    return words[perm], a, b


def launch(sign):
    return np.array([0, -2, 0, 1 - 1j, 2 * sign]) / np.sqrt(10)


def local(a, b):
    """Signed densities, also on coherent or mixed inputs by linearity."""
    kernel = (1 - 1j) * np.einsum("ij,jk->jik", b, a)
    return (
        2 * np.eye(5)[:, :, None] * np.eye(5)[None, :, :]
        - kernel
        - kernel.conj().transpose(0, 2, 1)
    )


def flight(sign, a, b):
    v = launch(sign)
    out = []
    readings = []
    for _ in range(5):
        rays = [
            [
                float(abs(v[j] + np.conj(w) * v[j + k]) ** 2 / 2)
                for w in (1, -1, 1j, -1j)
            ]
            for k in (1, 2)
            for j in range(5 - k)
        ]
        readings.append(dict(position=(abs(v) ** 2).tolist(), rays=rays))
        z = np.conj(b.conj().T @ v) * (a @ v)
        q = 2 * abs(v) ** 2 - 2 * ((1 - 1j) * z).real
        out.append(q.tolist())
        a, b, v = b, a, a @ v
    return dict(local=out, score=sum(out[0]), readings=readings)


def tagged(words, u):
    ends = words[:, [0, -1]]
    assert all((ends[i] != ends[j]).all() for i, j in PAIRS)
    lift = (words == 0) / 2
    vectors = lift @ np.stack([launch(-1), launch(1)], axis=1)
    i, j = zip(*PAIRS, strict=True)
    powers = np.array([np.linalg.matrix_power(u, n) for n in POWERS])
    m = powers[:, i, j]
    values = vectors.conj().T @ powers @ vectors
    coeff = np.linalg.solve(m, values[:, 0, 0] - values[:, 1, 1])
    return dict(
        words=words.tolist(),
        pairs=[list(p) for p in PAIRS],
        powers=list(POWERS),
        weight_sum=float(sum(abs(coeff))),
        determinant_magnitude=float(abs(np.linalg.det(m))),
    )


def read():
    _, a, b = guide()
    words, x, y = guide(True)
    return dict(
        base_chart=base.src.shared_relays.preparation(4),
        vacancy_at_483=dict(
            transfer_to_482=1, field_483_to_482=5, minimum_internal_square_sum=15
        ),
        prior=sha256(base.OUT.read_bytes()).hexdigest(),
        minus=flight(-1, a, b),
        plus=flight(1, a, b),
        tagged=tagged(words, y @ x),
    )


if __name__ == "__main__":
    print(json.dumps(read(), indent=2))
