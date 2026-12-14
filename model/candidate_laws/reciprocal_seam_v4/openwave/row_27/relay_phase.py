"""Two coherent returns with a compulsory reset of the sender after B."""

from hashlib import sha256
from itertools import permutations
import json
from pathlib import Path

import numpy as np

from . import first_answer as first

OUT = Path(__file__).with_suffix(".json")
UNIT = 10**10
# Local phase controls before and after the intermediate B. Units pi/6.
# Rows address 291 and 290 respectively, independent of sender.
SETTINGS = {
    "bare": ((0, 0), (0, 0)),
    "291": ((1, 0), (0, 0)),
    "290": ((0, 0), (1, 0)),
    "opposed": ((0, 0), (1, -1)),
}
GRID = np.arange(243).reshape((3,) * 5)
MIXED = np.eye(3) / 3


def twirl(rho):
    """216 common frame choices. Take the phase average by a residue test."""
    key = np.array([(first.DIGITS == i).sum(axis=0) % 3 for i in (1, 2)])
    temp = rho * (key[:, :, None] == key[:, None, :]).all(axis=0)
    base = np.zeros_like(temp, complex)
    for perm in permutations(range(3)):
        ind = np.ravel_multi_index(np.array(perm)[first.DIGITS], GRID.shape)
        base += temp[np.ix_(ind, ind)] / 6
    k = np.arange(3)
    out = base / 4
    for b in k:
        u = np.exp(2j * np.pi * (b * k[:, None] ** 2 + np.outer(k, k)) / 3) / np.sqrt(3)
        v = np.kron(u, np.kron(u, np.kron(u, np.kron(u, u))))
        out += v @ base @ v.conj().T / 4
    return out


def replace(rho, j, value):
    idx = GRID.swapaxes(0, j).ravel()
    rest = np.trace(rho[np.ix_(idx, idx)].reshape(3, 81, 3, 81), axis1=0, axis2=2)
    return np.kron(value, rest)[np.ix_(idx, idx)]


def port(z):
    return np.outer([1, z, 0], [1, np.conj(z), 0]) / 2


def phase(rho, j, count):
    z = np.exp(1j * count * np.pi / 6 * (first.DIGITS[j] == 1))
    return z[:, None] * rho * z.conj()


def run(rho, layers, sender, early, late):
    a, b = layers
    idx = GRID.swapaxes(0, sender).reshape(3, 81)
    rates = np.zeros((2, 2, 2))
    for n, sign in enumerate((1, -1)):
        v = a @ replace(rho, sender, port(sign)) @ a.conj().T
        for mark in (0, 1):
            x = phase(v, 1 - sender, early + 6 * mark)
            x = phase(b @ x @ b.conj().T, 1 - sender, late)
            x = a @ replace(x, sender, MIXED) @ a.conj().T
            reduced = np.trace(
                x[np.ix_(idx.ravel(), idx.ravel())].reshape(3, 81, 3, 81),
                axis1=1,
                axis2=3,
            )
            rates[mark, n] = [np.vdot(port(z), reduced).real for z in (1, 1j)]
    return rates


def cases():
    ref, odd, layers, _ = first.w.contact_clock.prepare()
    psi, _ = first.pair.launch()
    _, _, y = first.w.contact_clock.c.score_clock.launches()
    # An antisymmetric 290,481,483 triple masks the unmarked reverse echo.
    singlet = np.zeros((3, 3, 3))
    for i in range(3):
        singlet[i, (i + 1) % 3, (i + 2) % 3] = 1
        singlet[i, (i + 2) % 3, (i + 1) % 3] = -1
    blind = np.kron(MIXED, np.kron(np.outer(singlet, singlet) / 6, MIXED))
    return layers, dict(
        reference=ref,
        uniform=np.eye(243) / 243,
        odd=odd,
        Y=np.outer(y, y) / 10,
        psi=psi,
        conjugate=psi.conj(),
        blind=blind,
    )


def read():
    layers, inputs = cases()
    arms = {}
    for key, rho in inputs.items():
        averaged = twirl(rho)
        arms[key] = {}
        for label, angles in SETTINGS.items():
            data = [run(averaged, layers, j, *angles[1 - j]) for j in (1, 0)]
            arms[key][label] = np.rint(np.array(data) * UNIT).astype(np.int64).tolist()
    return dict(
        chart=json.loads(first.OUT.read_bytes())["chart"],
        first_answer_sha256=sha256(first.OUT.read_bytes()).hexdigest(),
        senders=[290, 291],
        unit=UNIT,
        controls={k: np.asarray(v).tolist() for k, v in SETTINGS.items()},
        axes=["sender", "relay mark 0 or pi", "tag + or -", "real or imaginary hit"],
        returns_at=3,
        arms=arms,
        proper_rate_ratio=None,
    )


if __name__ == "__main__":
    print(json.dumps(read(), indent=2))
