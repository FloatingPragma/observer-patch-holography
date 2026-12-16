"""The moving face current is its own momentum, with a site pressure."""

import json
from pathlib import Path

import numpy as np

from . import neutral_balance as nb

OUT = Path(__file__).with_suffix(".json")
U = (0, 4, 0, 4, 4, 0)
V = (0, 4, 4, 0, 4, 0)
CODE = nb.ID[[nb.WORDS.index(s) for s in (U, V)]].T


def letter(i):
    return np.diag(np.array(nb.WORDS)[:, i - 1] / 4)


def frame(parity):
    """Site energies, rightward face currents, site pressures, on a single cut."""
    p = nb.P
    q = [2 * p[0]]
    for j in range(4):
        a, b = (j, j + 1) if j % 2 == parity else (j + 1, j)
        q.append(p[a] + 2 * nb.pull(nb.T[a], p[b]))
    q = np.stack([*q, 2 * p[4]])
    active = np.zeros_like(p)
    active[parity::2] = p[parity::2]

    def incident(links):
        return np.pad(links, ((0, 1), (0, 0), (0, 0))) + np.pad(
            links, ((1, 0), (0, 0), (0, 0))
        )

    available = q - incident(active)
    current = available[:-1] - available[1:]
    current[parity::2] = 0
    return q, current, q - incident(p)


def check(parity):
    q, current, pressure = frame(parity)
    gate = (nb.A, nb.B)[parity]
    q1, j1, h1 = [nb.pull(gate, x) for x in frame(1 - parity)]
    assert not np.any(q1 - q + np.diff(current, axis=0, prepend=0, append=0))
    assert not np.any(j1 - current + np.diff(h1, axis=0))
    assert not np.any((q1 - q).sum(axis=0))
    assert not np.any((q - pressure).sum(axis=0) - 2 * nb.P.sum(axis=0))
    for h in pressure[1:-1]:
        assert not np.any(h @ (2 * h + nb.ID) @ (2 * h - 3 * nb.ID))
    return nb.flat(current, 32).rank()


def infer(p0, p2, p3):
    """Slot 3's terminal label frequencies on separate unprobed runs."""
    return {
        "centre_flux": p0 + 4 * p2 - 3.5,
        "total": 7 + p0 + 4 * p2 - 8 * p3,
        "end_at_four": 0.125 + 9 * p0 / 16 + p2 - p3,
    }


def trial(psi):
    initial = psi
    centre = []
    for gate in (nb.B, nb.A) * 2:
        centre.append(float((psi.conj() @ letter(3) @ psi).real))
        psi = gate @ psi
    predicted = infer(centre[0], centre[2], centre[3])
    held = float((psi.conj() @ letter(1) @ psi).real)
    q, current, h = frame(1)

    def mean(matrix):
        return float((initial.conj() @ matrix @ initial).real)

    assert predicted == {
        "centre_flux": mean(current[2]),
        "total": mean(q.sum(axis=0)),
        "end_at_four": held,
    }
    return {
        "p3_by_stop": centre,
        "pressure_3_4": [mean(h[2]), mean(h[3])],
        "predicted": predicted,
        "observed_end": held,
    }


def receipt():
    return {
        "scope": "Calculated six-slot terminal probabilities. One link per visit.",
        "independent_faces_B_A": [check(i) for i in (1, 0)],
        "from_u": trial(nb.T[2] @ CODE[:, 0]),
        "from_v": trial(nb.T[2] @ CODE[:, 1]),
    }


if __name__ == "__main__":
    OUT.write_text(json.dumps(receipt(), indent=2) + "\n")
