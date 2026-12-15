"""Read a steady action on a single causal cut. Test the positive-score restriction."""

from itertools import combinations, product
from pathlib import Path
import json

import numpy as np

from . import branch_meter as m
from . import rim_clock as r

OUT = Path(__file__).with_suffix(".json")
SCALE = 10**10
SAMPLE = (0, 2, 4, 5, 6, 8, 9)
H = (6, 2, 4, 3, 6, 6, 6)
D = np.array([[1, -1, 0], [0, -1, 1]])


def readings(states, i, j):
    u = r.cut(9, i, j)[1:4]
    s = u @ states @ u.conj().T
    parts = [np.trace(states, axis1=-2, axis2=-1).real]
    parts.extend(s[..., k, k].real for k in range(3))
    for k, right in combinations(range(3), 2):
        parts.extend([2 * s[..., k, right].real, 2 * s[..., k, right].imag])
    return np.stack(parts)


def local_block(t, i, j):
    u = D @ r.cut(t, i, j)[1:4]
    return u @ np.einsum("k,kij->ij", H, m.basis()) @ u.conj().T


def pack(x):
    return np.rint(SCALE * x).astype(np.int64).tolist()


def receipt():
    omega, v, _ = r.g.a.modes()
    w = np.einsum("ji,zjk,ki->iz", v.conj(), m.basis(), v).real
    survey = readings(m.basis(), 1, 0)[list(SAMPLE)]
    decode = w @ np.linalg.inv(survey)
    rates = readings(r.PREPARATIONS / 7, 1, 0)[list(SAMPLE)]
    table = {}
    for i, j in product(range(3), repeat=2):
        a = local_block(9, i, j) * 64
        table[str(i) + str(j)] = dict(
            BCD=list(r.stops(9, i, j)),
            rank=int(np.linalg.matrix_rank(readings(m.basis(), i, j), tol=1e-11)),
            leading_minors_times_64=[
                int(a[0, 0].real),
                int(round(np.linalg.det(a).real)),
            ],
        )
    return dict(
        manifest_sha256=r.g.a.DATA["manifest_sha256"],
        letters=r.g.ALL,
        scale=SCALE,
        columns=["norm", "nC", "XB XC", "-XB YC", "XB XD", "XC XD", "YC XD"],
        trial_order=["half quiet", "X/7", "Y/7"],
        rates=pack(rates.T),
        weight_decoder=pack(decode),
        phase_decoder=pack(omega @ decode),
        phase=pack(omega @ decode @ rates),
        witness=list(H),
        witness_phase=pack(omega @ w @ H),
        cuts=table,
    )


if __name__ == "__main__":
    OUT.write_text(json.dumps(receipt(), indent=2) + "\n")
