"""Remove the shared perpendicular frame and check the same paid-charge tests."""

from dataclasses import replace
import json

import numpy as np

from ..joint_price import bath
from ..lift import paths, pilot
from . import fork, receiver


def unit(vector):
    n = np.asarray(vector, dtype=float)
    return n/np.linalg.norm(n)


def determinant(data, vectors):
    rows = np.array([unit(vectors[data.h, j]) for j in (data.a, data.b, data.c)])
    return dict(square=float(np.linalg.det(rows)**2),
                sine=float(np.linalg.norm(np.cross(rows[0], rows[1]))))


def direct(data, vectors):
    """Use one Hermitian representative of a link at both endpoints."""
    local = {}
    for x, peers in data.ports.items():
        local[x] = [1j*fork.half_turn(vectors[min(x, y), max(x, y)]) for y in peers]
    return replace(data, direct=local)


def check(book, data, side):
    # Outward signed differences must close as integers before normalization.
    for x, peers in data.ports.items():
        if len(peers) == 3:
            triples = [book.vectors[x, j] for j in peers]
            if any(sum(col) for col in zip(*triples, strict=True)):
                raise ValueError("Measured port differences did not close")
    raw = direct(data, book.vectors)
    relative, _ = fork.compare(raw, data.h)
    aligned = np.array([1., 0., 0., 0.])
    probability = np.linalg.norm(aligned-relative @ aligned)**2/4
    word = book.routes[side]
    spin, exchange, _ = receiver.unmarked(raw, word, True)
    framed, _, _ = receiver.unmarked(data, word, True)
    return dict(hub=data.h, geometry=determinant(data, book.vectors),
                aligned=float(probability), primary_error=float(np.linalg.norm(spin-framed)),
                rotated=float(receiver.rates(spin, exchange).mean()))


def compare():
    book, fixture = paths.prepare()
    data = [fork.junction(book, side) for side in range(2)]
    forecast = [[determinant(d, v) for d in data] for v in pilot.tables(book, fixture)]
    return dict(manifest_sha256=bath.source.waves.step.PIN, forecasts=forecast,
                actual=[check(book, d, i) for i, d in enumerate(data)])


if __name__ == "__main__":
    print(json.dumps(compare(), indent=2, allow_nan=False))
