"""Randomize one native port axis and compare information at the two receivers."""

from hashlib import sha256
import json
from pathlib import Path

import numpy as np

from . import boundary_signals as b
from ..row_27 import port_pulse as port

OUT = Path(__file__).with_suffix(".json")
COUNTS = 18
UNIT = 10**11
TURNS = (0, 4, 6)
PROBS = np.array([1, 8, 3]) / 12


def pack(x):
    return np.rint(UNIT * np.asarray(x)).astype(np.int64).tolist()


def entropy(rho):
    eig = np.linalg.eigvalsh(rho)
    assert eig.min() > -1e-12 and abs(eig.sum() - 1) < 1e-10
    eig = eig[eig > 1e-13]
    return float(-eig @ np.log(eig))


def axes():
    phi = (1 + np.sqrt(5)) / 2
    return np.array(
        [
            np.roll([0, s, t * phi], j)
            for s in (1, -1)
            for t in (1, -1)
            for j in range(3)
        ]
    ) / np.sqrt(1 + phi**2)


def pulse(v, n):
    u = np.eye(3)[np.argmin(abs(v))]
    p = (u - 1j * np.cross(v, u)) / np.sqrt(2)
    pp = np.outer(p, p.conj())
    # Inverse pairs fill the unused bookings. No idle release steps.
    plus = np.eye(3) + np.expm1(1j * port.ANG) * pp
    minus = np.eye(3) + np.expm1(-1j * port.ANG) * pp.conj()
    return np.linalg.matrix_power(plus @ minus, n)


def channel():
    return sum(
        w * np.kron(g, g.conj()) / 12
        for n, w in zip(TURNS, PROBS, strict=True)
        for v in axes()
        for g in [pulse(v, n)]
    )


def encode(channel, rho):
    r = rho.reshape(3, 81, 3, 81).transpose(0, 2, 1, 3).reshape(9, -1)
    return (channel @ r).reshape(3, 3, 81, 81).transpose(0, 2, 1, 3).reshape(243, 243)


def trial(rho, unitary, code):
    # Full register, then the common 480 receptor. Pulse entropies
    # are independent of axis by common rotation invariance.
    pooled = unitary @ encode(code, rho) @ unitary.conj().T
    v = axes()[-3]
    p = port.rays()[0]
    encoded = []
    small = []
    hits = []
    for n in TURNS:
        op = unitary @ np.kron(pulse(v, n), np.eye(81))
        out = op @ rho @ op.conj().T
        encoded.append(entropy(out))
        receptor = np.einsum("aiaj->ij", out.reshape(81, 3, 81, 3))
        small.append(entropy(receptor))
        hits.append((p.conj() @ receptor @ p).real)
    marginal = np.einsum("aiaj->ij", pooled.reshape(81, 3, 81, 3))
    return dict(
        encoded=pack(encoded),
        pool=pack(entropy(pooled)),
        full_information=pack(entropy(pooled) - PROBS @ encoded),
        hit_480=pack(hits),
        information_480=pack(entropy(marginal) - PROBS @ small),
        same_label_even=pack((1 + np.vdot(rho, rho).real) / 2),
        independent_labels_even=pack((1 + np.vdot(pooled, pooled).real) / 2),
    )


def samples():
    records = [b.OUT.with_name("lag_reserve.json"), b.OUT]
    src, signals = [json.loads(file.read_bytes()) for file in records]
    assert src["chart"] == signals["chart"]
    assert src["scale"] == signals["scale"]
    trials = signals["readings"]
    a = np.array(src["reference"])
    r = np.array(src["through_lag"][2]["rival"])
    w = np.array(trials["weak"]["weights"])
    assert np.max(abs(a - trials["reference"]["weights"])) <= 1
    assert np.max(abs(r - trials["max_hidden"]["weights"])) <= 1
    bank, d = b.lines()
    assert d.tolist() == signals["d"]
    weights = dict(A=a, B=r, weak=w, shifted=w + (a - r) / 2)
    cases = {}
    for k, row in weights.items():
        assert row.min() > 0 and row.sum() == src["scale"]
        cases[k] = np.tensordot(row / src["scale"], bank, axes=1)
    return dict(
        chart=src["chart"],
        inputs={f.name: sha256(f.read_bytes()).hexdigest() for f in records},
    ), cases


def read():
    meta, cases = samples()
    code = channel()
    _, (a, b_gate) = b.sr.inputs()
    u = np.linalg.matrix_power(b_gate @ a, COUNTS // 2)
    return dict(
        **meta,
        unit=UNIT,
        elapsed=COUNTS,
        turns=list(TURNS),
        twelfths=[1, 8, 3],
        results={k: trial(v, u, code) for k, v in cases.items()},
    )


if __name__ == "__main__":
    print(json.dumps(read(), indent=2, allow_nan=False))
