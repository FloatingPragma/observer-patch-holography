"""Two coherent charges, all terminal c1 and address probabilities."""

import argparse
from itertools import combinations, product
import json
from pathlib import Path

import numpy as np
from scipy.linalg import hadamard

from ....electric import swap_term
from ..pair_response import measure as native

HERE = Path(__file__).parent
DIV = 10**12
T = 32
BITS = list(product(range(2), repeat=2))
READERS = [np.eye(2), native.J[:, 1:], native.J[:, 1:] * [1, 1j]]
KRAUS = [np.kron(p, q) for p in READERS for q in READERS]


def history(gate, ij, bits, programmes, m, after=None):
    label = [m] * 3
    for x, u in zip(ij, bits):
        label[x] = u
    phi = 1
    cloud = np.zeros(len(gate.f.phi), complex)
    rotate = np.exp(-1j * gate.f.phi)
    for t in range(T + 1):
        if after is not None and t == T // 2:
            label[3 - sum(ij)] = after
        for x, u, seq in zip(ij, bits, programmes):
            goal = u if t == T or seq[t] > 0 else 1 - u
            if label[x] != goal:
                left, right = [(5, 4), (4, 5)][label[x]]
                y = swap_term(left, right, 3 * label[x])
                assert (y.left, y.right, y.amplitude, y.flux) == (
                    right,
                    left,
                    1,
                    3 * goal,
                )
                label[x] = goal
        if t < T:
            p, d = gate.free(tuple(label), 1)
            cloud *= rotate
            phi *= p * np.exp(1j * np.vdot(cloud, d).imag)
            cloud += d
    return phi, cloud


def readout(gate, ij, programmes):
    rho = np.zeros((4, 4), complex)
    for m in range(2):
        histories = [history(gate, ij, bits, programmes, m) for bits in BITS]
        rho += np.array([[gate.inner(y, x) for y in histories] for x in histories]) / 8
    tape = rho.copy()
    tape[2:, :2] = 0
    tape[:2, 2:] = 0
    for state in (rho, tape):
        counts = []
        for op in KRAUS:
            z = np.diag(op @ state @ op.conj().T)
            assert (
                max(abs(z.imag)) < 1e-11
                and abs(z.sum() - 1) < 1e-11
                and min(z.real) > -1e-11
            )
            counts.extend(np.rint(DIV * z.real).astype(int).tolist())
        yield counts


def compare(mounted):
    field, pairs, meta = native.preparation(
        native.LDC, native.MANIFEST if mounted else None
    )
    gate = native.Instrument(field, pairs)
    assert all(p["displacement"] == 3 for p in pairs)
    rows = []
    for ij in combinations(range(3), 2):
        for k, x in enumerate(hadamard(T)):
            rows.append([*ij, k, *readout(gate, ij, (x, (-1) ** np.arange(T)))])
        for c in (1, 2, 4, 8):
            x = np.repeat([1, -1] * c, T // (2 * c))
            y = np.roll(x, T // (4 * c))
            rows.append([*ij, -c, *readout(gate, ij, (x, y))])
    return dict(
        manifest=meta["manifest_sha256"],
        design=native.sha(HERE / "DESIGN.md"),
        pairs=[list(p["owners"]) for p in pairs],
        T=T,
        unit=DIV,
        rows=rows,
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    ap = argparse.ArgumentParser()
    ap.add_argument("--archive-only", action="store_true")
    ap.add_argument("--write", action="store_true")
    opt = ap.parse_args()
    data = compare(not opt.archive_only)
    p = HERE / "records.json"
    if opt.write:
        with p.open("x") as f:
            f.write(json.dumps(data, separators=(",", ":")) + "\n")
    reference = json.loads(p.read_text())
    a, b = data.pop("rows"), reference.pop("rows")
    assert data == reference and len(a) == 108
    for i, j in zip(a, b, strict=True):
        assert i[:3] == j[:3]
        np.testing.assert_allclose(i[3:], j[3:], rtol=0, atol=10)
    print(f"{len(a)} two-clock settings, all word and phase records verified.")
