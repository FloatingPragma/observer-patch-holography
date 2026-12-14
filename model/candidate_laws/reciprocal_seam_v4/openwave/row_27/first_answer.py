"""Timed first answers at 291 after one tagged or phase-coded send from 290."""

from hashlib import sha256
import json
from pathlib import Path

import numpy as np

from . import word_beat as w
from ..row_26 import stationary_pair as pair

OUT = Path(__file__).with_suffix(".json")
UNIT = 10**10
HORIZON = 512
DIGITS = np.indices((3,) * 5).reshape(5, -1)
DARK = DIGITS.min(axis=0) > 0
HIT = DIGITS[0] == 0


def inputs():
    f, cases = w.trials()
    # Average over the twelve chosen rays in a chart carrying each to colour 1.
    # Reference, random odd pair and uniform are invariant.
    k = np.arange(3)
    bases = [np.eye(3)] + [
        np.exp(2j * np.pi * (j * k**2 + np.outer(k, k)) / 3) / np.sqrt(3) for j in k
    ]
    rotations = []
    for frame in bases:
        for shift in k:
            v = np.roll(frame, -shift, axis=0).conj()
            rotations.append(np.kron(np.kron(v, v), np.kron(v, np.kron(v, v))))
    arms = {key: cases[key] for key in ("reference", "odd")}
    arms["uniform"] = np.eye(243) / 243
    for key, rho in [
        ("Y", cases["Y"]),
        ("psi", cases["psi"]),
        ("conjugate", cases["psi"].conj()),
    ]:
        arms[key] = sum(u @ rho @ u.conj().T for u in rotations) / 12
    return f, arms


def send(rho):
    # Trace out 290 for the reset trials. The phase trials keep the stock.
    where = np.arange(243).reshape((3,) * 5).swapaxes(0, 1).ravel()
    rest = np.trace(rho[np.ix_(where, where)].reshape(3, 81, 3, 81), axis1=0, axis2=2)
    for value in (np.diag([1, 0, 0]), np.eye(3) / 3):
        yield np.kron(value, rest)[np.ix_(where, where)]
    for sign in (-1, 1):
        z = np.exp(1j * sign * np.pi / 6 * (DIGITS[1] == 0))
        yield z[:, None] * rho * z.conj()


def survival(f):
    """Pull back a miss sequence. B cannot touch 291, so check after BA."""
    t = f.copy()
    t[HIT] = 0
    partial = t.conj().T @ t
    short = [np.eye(243), partial]
    for _ in range(2):
        short.append(t.conj().T @ short[-1] @ t)
    n = 1
    while n < HORIZON:
        partial = partial + t.conj().T @ partial @ t
        t = t @ t
        n *= 2
    assert n == HORIZON
    return np.stack(
        [
            *(a - b for a, b in zip(short[:-1], short[1:], strict=True)),
            t.conj().T @ t,
            partial / HORIZON,
        ]
    )


def pack(values):
    return np.rint(np.asarray(values) * UNIT).astype(np.int64).tolist()


def read():
    f, arms = inputs()
    effects = survival(f)
    rows = {}
    for name, rho in arms.items():
        assert np.linalg.norm(f @ rho - rho @ f) < 1e-11
        q = [(1 - np.trace(rho[p]).real) / 2 for p in pair.SWAP[::2]]
        records = {}
        for action, s in zip(
            ("tag", "blank", "negative", "positive"), send(rho), strict=True
        ):
            rates = np.einsum("kab,ba->k", effects, s).real
            records[action] = pack(rates)
        rows[name] = dict(outer_inner=pack(q), sends=records)
    src = json.loads(pair.OUT.read_bytes())
    return dict(
        chart=src["chart"],
        preparation_sha256=sha256(pair.OUT.read_bytes()).hexdigest(),
        sender=290,
        receiver=291,
        unit=UNIT,
        columns=["first_1", "first_3", "first_5", "miss_all", "miss_uniform_deadline"],
        deadlines=HORIZON,
        arms=rows,
        proper_delay=None,
    )


if __name__ == "__main__":
    print(json.dumps(read(), indent=2))
