"""Triplet colours with vacancies, then three holders with one colour mark."""

import json

import numpy as np

from ...dynamics import Sector


def routing():
    # A terminal amplitude on the same vacancy path for all three colours.
    output = []
    for colour in (1, 2, 3):
        path = Sector([(0, 1), (1, 2)], {0: colour, 1: 0, 2: 0}, [0, 0])
        index = path.words.index((0, 0, colour))
        assert all(sum(value != 0 for value in word) == 1 for word in path.words)
        output.append(path.evolve(2)[index])
    return np.diag(output)


def sweep(reverse):
    edges = [(0, 1), (1, 2)]
    tags = [(2, 1, 1), (1, 2, 1), (1, 1, 2)]
    path = Sector(edges[::-1] if reverse else edges, dict(enumerate(tags[0])), [0, 0])
    assert all(f == (0, 0) for f in path.fluxes)
    mapping = [path.words.index(w) for w in tags]
    return np.column_stack([path.evolve(2, np.eye(3)[j])[mapping] for j in mapping])


def read():
    t = routing()
    u, v = sweep(False), sweep(True)
    mix = np.array([1, -1, 0]) / np.sqrt(2)
    sym = np.ones(3) / np.sqrt(3)

    def plus(v1, v2):
        return float(np.linalg.norm(v1 + v2) ** 2 / 4)

    return {
        "one_colour_amplitude": [t[0, 0].real, t[0, 0].imag],
        "one_colour_deviation": float(np.linalg.norm(t - np.eye(3) * np.trace(t) / 3)),
        "last_forward": abs(u[2, 0]) ** 2,
        "last_reverse": abs(v[2, 0]) ** 2,
        "mixed_plus": plus(u @ mix, v @ mix),
        "symmetric_plus": plus(u @ sym, v @ sym),
    }


if __name__ == "__main__":
    print(json.dumps(read(), indent=2))
