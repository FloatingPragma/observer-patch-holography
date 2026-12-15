"""Retain every comparison at the ends. Test the entropy of ordered scores."""

import json
from functools import lru_cache
from itertools import permutations
from math import log, sqrt
from pathlib import Path
import numpy as np

from ..row_19 import shared_pointer
from . import boundary_read as end, joint_regions as region, ordered_reference as ref

OUT = Path(__file__).with_suffix(".json")
BETA = 2 * log(2) / 3
VALUES = np.array([0.0, 1.5 - sqrt(3) / 2, 1.5 + sqrt(3) / 2, 3.0])
RANKS = [10, 8, 8, 1]
UNIT = 10**11
WORDS = np.indices((3,) * 4).reshape(4, 81)
ONE = np.eye(3)


def pack(x):
    return np.rint(UNIT * np.asarray(x)).astype(np.int64).tolist()


def entropy(p):
    x = np.asarray(p)
    x = x[x > 0]
    return float(-x @ np.log(x))


def fill(v):
    """Six rays on the orthogonal complement, with a fixed completion."""
    anchor = ONE[int(np.argmin(np.round(abs(v), 12)))]
    a = anchor - v * np.vdot(v, anchor)
    a = a / np.linalg.norm(a)
    b = np.cross(v, a).conj()
    for w in [a, b, *[(a + p * b) / sqrt(2) for p in (1, -1, 1j, -1j)]]:
        yield np.column_stack((v, w, np.cross(v, w).conj()))


def frames():
    for v, weight in region.rays():
        for u in fill(v):
            yield u, weight / 6


def eigenvectors():
    """Diagonalize two small registered supports, independent of the certificate."""
    for stock, centres in ref.MODES:
        strings = sorted(set(permutations(stock)))
        index = {w: i for i, w in enumerate(strings)}
        eye = np.eye(len(strings), dtype=complex)
        f = eye
        for j in (0, 2, 4, 1, 3):
            perm = [index[w[:j] + (w[j + 1], w[j]) + w[j + 2 :]] for w in strings]
            f = (f + 1j * f[perm]) / (1 + 1j)
        vals, vec = np.linalg.eigh((0.5 - 1j) * f + (0.5 + 1j) * f.conj().T)
        for c in centres:
            (k,) = np.flatnonzero(abs(vals - c / 1e5) < 1e-5)
            ket = np.zeros((3,) * 6, complex)
            ket[tuple(np.array(strings).T)] = vec[:, k]
            yield ket.ravel()


@lru_cache(maxsize=1)
def reference():
    """The four interior holders just before B, summed over the common frames."""
    w = ref.certificate()
    pre = np.zeros((81, 81), complex)
    for z, weight in zip(eigenvectors(), w[:-1], strict=True):
        y = z.reshape(3, 81, 3).transpose(1, 0, 2).reshape(81, 9)
        pre += weight * (y @ y.conj().T)
    rho = w[-1] * np.eye(81, dtype=complex) / 81
    for u, weight in frames():
        uu = np.kron(u, u)
        v = np.kron(uu, uu)
        rho += weight * v @ pre @ v.conj().T
    return rho


def turn(j):
    return np.kron(np.eye(3**j), np.kron(end.TURN, np.eye(3 ** (2 - j))))


A = turn(0) @ turn(2)
MID = turn(1)


def triples(rho):
    x = rho.reshape(27, 3, 27, 3).trace(axis1=1, axis2=3)
    y = rho.reshape(3, 27, 3, 27).trace(axis1=0, axis2=2)
    reverse = np.arange(27).reshape(3, 3, 3).transpose(2, 1, 0).ravel()
    return x, y[np.ix_(reverse, reverse)]


def ordered(origin):
    a, b = np.kron(ONE, end.TURN), np.kron(end.TURN, ONE)
    if origin == "A":
        a, b = b, a
    return np.eye(27) - a.real + 2 * a.conj().T @ (np.eye(27) - b.real) @ a


def labels(origin):
    """Project standard words and orthonormalize in each score eigenspace."""
    q = ordered(origin)
    eye = np.eye(27)
    out = []
    for v, r in zip(VALUES, RANKS, strict=True):
        proj = eye
        for x in VALUES:
            if x != v:
                proj = proj @ (q - x * eye) / (v - x)
        cols = []
        for y in proj.T:
            z = y.copy()
            for u in cols:
                z -= u * np.vdot(u, z)
            if np.linalg.norm(z) > 1e-9:
                cols.append(z / np.linalg.norm(z))
        assert len(cols) == r
        out.extend(cols)
    return np.column_stack(out)


def detector():
    """Conditional on two mismatches. Include the failure flag in the report."""
    tables = []
    for f in end.guide.bases():
        m = end.receiver(f, f, correct=False)
        right = m.sum(axis=0)
        same = sum(m[i, i] for i in range(3))
        tables.append(
            [
                np.kron(same, np.eye(9)),
                sum(np.kron(h, end.SWAP @ h @ end.SWAP) for h in right),
                np.kron(np.eye(9), end.SWAP @ same @ end.SWAP),
            ]
        )
    return np.array([MID.conj().T @ e @ MID for e in np.mean(tables, axis=0)])


def flags(r):
    return np.array([8 / 9, r / 9, (1 - r) / 9])


def preparations():
    r = reference()
    for origin in ["B", "A"]:
        initial = r if origin == "B" else A.conj().T @ r @ A
        yield origin, "reference", initial
        for sign, name in [(1, "sum"), (-1, "difference")]:
            _, x = shared_pointer.pointer(initial, WORDS, (0, 2), sign)
            yield origin, name, x
        for sign, name in [(1, "motion_plus"), (-1, "motion_minus")]:
            v = np.zeros(81, complex)
            v[[27, 3]] = [1, sign * 1j]
            yield origin, name, np.outer(v, v.conj()) / 2
        yield origin, "three", np.diag(np.eye(81)[int("0120", 3)])


def report():
    lab = {k: labels(k) for k in "AB"}
    table = detector()
    outcomes = np.repeat(VALUES, RANKS)
    refp = np.exp(-BETA * outcomes)
    refp /= refp.sum()
    centre = refp @ outcomes
    m = 1 / 3 + (1 - centre) / 48
    gain = 432 * BETA / log((1 - m) / m)
    records = {}
    for origin, name, rho in preparations():
        trials = records.setdefault(origin, {})
        u = lab[origin]
        inside = np.asarray(
            [(u.conj().T @ q @ u).diagonal().real for q in triples(rho)]
        )
        send = A @ rho @ A.conj().T if origin == "A" else rho
        rates = np.array([np.vdot(e, send).real for e in table])
        outside = flags(rates @ [1, 4, 1] / 6)
        h = sum(entropy(x) for x in inside) / 2
        de = entropy(outside) - entropy(flags(m))
        dh = h - entropy(refp)
        trials[name] = dict(
            labels=pack(inside),
            end_matches=pack(rates),
            flags=pack(outside),
            scores=pack(inside @ outcomes),
            delta_H=pack(dh),
            delta_E=pack(de),
            slack=pack(-dh - gain * de),
        )
    return dict(
        chart=json.loads(region.OUT.read_bytes())["chart"],
        scale=UNIT,
        weights=pack(ref.certificate()),
        ordered_values=pack(VALUES),
        ranks=RANKS,
        beta=pack(BETA),
        gain=pack(gain),
        records=records,
    )


if __name__ == "__main__":
    OUT.write_text(json.dumps(report(), indent=2) + "\n")
