"""Nearest-neighbour pressure from the actual exchange response."""

from fractions import Fraction
import json
from pathlib import Path

from flint import nmod_mat
import numpy as np

from . import neutral_balance as n
from . import neutral_stress as stress

OUT = Path(__file__).with_suffix(".json")
GATES = (n.A, n.B)
WORDS = ("040044", "004404", "000444")


def balances(q, h):
    """Eliminate the link current by taking prefix energy differences."""
    flow = []
    for k, gate in enumerate(GATES):
        flow.append(np.cumsum(q[k] - n.pull(gate, q[1 - k]), axis=0))
    tests = []
    for k, gate in enumerate(GATES):
        tests.append(flow[k][-1:])
        previous = flow[1 - k][:-1] + np.diff(h[1 - k], axis=0)
        tests.append(flow[k][:-1] - n.pull(gate, previous))
    return np.concatenate(tests), np.stack(flow)[:, :-1]


def certificate():
    # Hermitian local effects modulo constants, independently at each site
    # and cut. A single modular minor suffices once a nonzero solution exists.
    prime = 1009
    cols = 344
    rows = np.zeros((cols, 12 * 400 + 2 * 12 * 20))
    u, v = np.triu_indices(20)
    s, t = np.tril_indices(20, -1)
    j = 0
    for i in range(6):
        sites = list(range(max(0, i - 1), min(6, i + 2)))
        for effect in list(n.basis(sites))[1:]:
            # Subtract the mean on the uniform coherent word sum.
            x = 20 * effect - effect.sum() * n.ID
            for c in range(2):
                for k in range(2):
                    z = np.zeros((2, 2, 6, 20, 20), complex)
                    z[c, k, i] = x
                    tests, _ = balances(*z)
                    blank = z[0].sum(axis=-1).ravel()
                    w = 1024 * np.concatenate(
                        [
                            tests[:, u, v].real.ravel(),
                            tests[:, s, t].imag.ravel(),
                            blank.real,
                            blank.imag,
                        ]
                    )
                    assert np.max(abs(w)) < 2**24 and np.all(w == np.rint(w))
                    rows[j] = w % prime
                    j += 1
    assert j == cols
    assert rows.shape[1] * prime**2 < 2**53
    gram = rows @ rows.T
    rank = nmod_mat((gram % prime).astype(int).tolist(), prime).rank()
    return {"columns": j, "modulus": prime, "rank_at_least": rank}


def held():
    """At B cut, continue freely. Read the leftmost A sign three visits later."""
    a, b = n.P[3], n.P[2]
    response = [n.pull(np.linalg.matrix_power(n.T[2], k), a) for k in range(4)]
    slope = (response[1] - response[3]) / 2
    assert np.array_equal(slope, 1j * (b @ a - a @ b))
    h = response[2] - 2 * slope
    q, current, pressure = stress.frame(1)
    assert np.array_equal(h, pressure[3])
    one = n.pull(n.B, n.P)
    two = n.pull(n.F, n.P)
    three = n.pull(n.B @ n.F, n.P)
    predicted = (h + n.P[1] + b + one[0] - one[2] - two[1]) / 2
    assert np.array_equal(predicted, three[0])
    x, y, z = [n.ID[n.WORDS.index(tuple(map(int, w)))] for w in WORDS]

    def trial(sign):
        psi = x - y + sign * 1j * z

        def read(op):
            return str(Fraction(float((psi.conj() @ op @ psi).real)) / 3)

        return {
            "p45_after_extra_34": list(map(read, response)),
            "slope": read(slope),
            "pressure_4": read(h),
            "flow_34": read(current[2]),
            "total": read(q.sum(axis=0)),
            "predicted_12": read(predicted),
            "held_12": read(three[0]),
        }

    return {"positive_i": trial(1), "negative_i": trial(-1)}


def receipt():
    return {"locality": certificate(), "readings": held()}


if __name__ == "__main__":
    OUT.write_text(json.dumps(receipt(), indent=2) + "\n")
