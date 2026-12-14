"""One signed colour exposure on a supplied single address before release."""

from fractions import Fraction
import json
from pathlib import Path

import numpy as np

from . import hidden_signal as h

OUT = Path(__file__).with_suffix(".json")
PATH = (291, 290, 481, 483, 480)
ANG = np.pi / 6
UNIT = 10**10


def rays():
    """One vertex of the native cell. Choose a transverse phase for the null."""
    v = np.array([0.0, 1.0, (1 + np.sqrt(5)) / 2])
    v /= np.linalg.norm(v)
    u = np.array([1.0, 0.0, 0.0])
    p = (u - 1j * np.cross(v, u)) / np.sqrt(2)
    q = p.conj()
    return p, q, (p + q + v) / np.sqrt(3)


def exposure(theta):
    p = rays()[0]
    return np.eye(3) + np.expm1(1j * theta) * np.outer(p, p.conj())


def measure(st, gates, sign):
    p, q, r = rays()
    pulse = np.kron(exposure(sign * ANG), np.eye(81))
    y = pulse @ st @ pulse.conj().T
    rays_at_receiver = np.stack([p, q, r])
    out, active = [], []
    for n in range(3):
        active.append(
            [(1 - np.trace(y[h.m.SWAPS[k]]).real) / 2 for k in (n % 2, n % 2 + 2)]
        )
        gate = gates[n % 2]
        y = gate @ y @ gate.conj().T
        row = []
        for j in (2, 3):
            ids = h.m.ROWS[j].ravel()
            local = np.trace(
                y[np.ix_(ids, ids)].reshape(3, 81, 3, 81), axis1=1, axis2=3
            )
            row.append(
                np.diag(rays_at_receiver.conj() @ local @ rays_at_receiver.T).real
            )
        out.append(row)
    return np.array(out), np.array(active)


def read():
    states, gates = h.h.distributions()
    old = json.loads(h.OUT.read_bytes())
    prediction = [
        [str(Fraction(x) / 2) for x in row] for row in old["plus_minus_contrast"][:3]
    ]
    signs = [1, -1, 0]
    assays = [[measure(state, gates, sign) for sign in signs] for state in states]

    def scaled(index):
        return (
            np.rint(UNIT * np.array([[v[index] for v in row] for row in assays]))
            .astype(int)
            .tolist()
        )

    return dict(
        prior_sha256=h.h.source.digest(h.OUT),
        path=list(PATH),
        order=["minus", "reference", "plus"],
        signed_sixth_turns_of_pi=signs,
        counts=[1, 2, 3],
        receivers=[481, 483],
        detectors=["aligned", "orthogonal", "unbiased"],
        pre_visit_links=[[0, 2], [1, 3], [0, 2]],
        predicted_aligned_contrast=prediction,
        unit=UNIT,
        rates=scaled(0),
        odd=scaled(1),
        physical_delay=None,
    )


if __name__ == "__main__":
    print(json.dumps(read(), indent=2))
