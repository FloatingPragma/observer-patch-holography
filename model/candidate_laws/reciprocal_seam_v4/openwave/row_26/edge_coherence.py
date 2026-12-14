"""A faithful coherent counterexample for a triple entropy comparison."""

from hashlib import sha256
from itertools import permutations
import json
from math import exp, sqrt
from pathlib import Path

import numpy as np
from scipy.linalg import expm

from . import overlap_reference as o
from . import shared_relays

OUT = Path(__file__).with_suffix(".json")
UNIT = 10**10


def pack(values):
    return np.rint(UNIT * np.asarray(values)).astype(np.int64).tolist()


def triple(first):
    ident = np.eye(27)
    grid = np.arange(27).reshape(3, 3, 3)
    odd = [(ident - ident[grid.swapaxes(j, j + 1).ravel()]) / 2 for j in (0, 1)]
    a, b = odd[first], odd[1 - first]
    gate = ident - (1 + 1j) * a
    q = a + 2 * gate.conj().T @ b @ gate
    return a, q + a + b, q + 2 * (a + b)


def prepare():
    s = o.patch.prepare()[0]
    g = 2 * s / 7
    low, high, alt = [exp(-g * x) for x in (1.5, 3.5, 5)]
    z = 10 + 8 * (low + high) + alt
    r = 4 * (low - high) / 5
    alpha = alt + r
    beta = r + 1j * (2 * (low + high) - 4 * alpha) / 3
    extra = 10 * (1 - alpha - r) / 21
    identity = np.eye(243)
    p = [(identity - o.swaps(3)(j, j + 1)) / 2 for j in range(4)]
    steps = [identity - (1 + 1j) * v for v in p]
    a, b = steps[0] @ steps[2], steps[1] @ steps[3]
    grid = np.arange(243).reshape((3,) * 5)
    sym = np.mean(
        [identity[grid.transpose(v).ravel()] for v in permutations(range(5))], axis=0
    )
    x = beta / (2 - 1j) ** 2 * (b @ a)
    rho = (alpha / 9 * identity + (x + x.conj().T) / 2 + extra * sym) / z
    return g, z, rho, (a, b)


def read():
    g, z, rho, (a, b) = prepare()
    assert np.linalg.norm((b @ a) @ rho - rho @ (b @ a)) < 1e-13
    assert abs(np.trace(rho) - 1) < 1e-13
    rows = []
    for phase, reference in enumerate([rho, a @ rho @ a.conj().T]):
        for j in range(3):
            part = o.region(reference, j, 3)
            odd, h, m = triple((phase + j) % 2)
            _, v = np.linalg.eigh(h)
            prob = np.diag(v.conj().T @ part @ v).real
            blank = expm(-g * h) / z
            unread = (v * prob) @ v.conj().T
            assert np.linalg.norm(unread - blank) < 1e-13
            assert (
                np.linalg.norm(
                    (v @ np.diag(-np.log(prob)) @ v.conj().T)
                    - g * h
                    - np.log(z) * np.eye(27)
                )
                < 1e-12
            )
            sharp = np.trace(odd @ part).real
            marked = np.trace(odd @ unread).real
            rows.append(
                dict(
                    phase=phase,
                    triple=j,
                    basis_probabilities=pack(prob),
                    current_odd=pack(sharp),
                    after_mark=pack(marked),
                    mean_M=pack(np.trace(part @ m).real),
                    lost_purity=pack(np.trace(part @ part - unread @ unread).real),
                )
            )
    return dict(
        chart=shared_relays.preparation(4),
        unit=UNIT,
        slope_receipt_sha256=sha256(o.patch.OUT.read_bytes()).hexdigest(),
        g=pack(g),
        z=pack(z),
        min_eigenvalue=pack(np.linalg.eigvalsh(rho)[0]),
        overlap=pack(5 / (2 * sqrt(7))),
        rows=rows,
    )


if __name__ == "__main__":
    print(json.dumps(read(), indent=2))
