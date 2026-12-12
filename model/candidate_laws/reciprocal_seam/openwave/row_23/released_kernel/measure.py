"""Direct resolution of both c1 records after a square wave of sharp swaps."""

import argparse
import json
from itertools import product
from pathlib import Path

import numpy as np

from ....electric import swap_term
from ..pair_response import measure as native

HERE = Path(__file__).parent
BITS = list(product((0, 1), repeat=2))
T = 64
DIV = 10**12
MASKS = list(product([1, 1j, -1, -1j], [1, 1j, -1, -1j]))


def wave(cycles, first):
    out = []
    bit = first
    for j in range(T):
        if cycles and j and j % (T // (2 * cycles)) == 0:
            x, y = ([5, 4], [4, 5])[bit]
            move = swap_term(x, y, 3 * bit)
            bit = 1 - bit
            assert (move.left, move.right, move.amplitude, move.flux) == (
                y,
                x,
                1,
                3 * bit,
            )
        out.append(bit)
    return out


def history(gate, i, drive, pair):
    free = iter(pair)
    x = [next(free) if j != i else 0 for j in range(3)]
    phase = 1
    cloud = np.zeros(len(gate.f.phi), complex)
    turn = np.exp(-1j * gate.f.phi)
    for x[i] in drive:
        p, d = gate.free(tuple(x), 1)
        cloud *= turn
        phase *= p * np.exp(1j * np.vdot(cloud, d).imag)
        cloud += d
    return phase, cloud


def count(gate, i, drive):
    terms = [history(gate, i, drive, w) for w in BITS]
    J = native.J[:, 1:]
    both = np.kron(J, J)
    weights = np.array([[u**j * v**k for j, k in BITS] for u, v in MASKS])
    U = both * weights[:, None, :] / 2
    gram = np.array([[gate.inner(b, a) for b in terms] for a in terms])
    outcomes = []
    for mark in (0, 1, 2):
        G = gram.copy()
        if mark:
            x = np.array(BITS)[:, mark - 1]
            G[x[:, None] != x] = 0
        probs = np.einsum("mji,ik,mjk->mj", U, G, U.conj()).real
        assert np.min(probs) > -1e-12
        np.testing.assert_allclose(probs.sum(axis=1), 1, atol=1e-11, rtol=0)
        # The unmarked table is full. Marked controls retain only the two blanks.
        outcomes.append(
            np.rint(DIV * (probs if not mark else probs[:, 0])).astype(int).tolist()
        )
    return outcomes


def collect(mounted):
    field, pairs, meta = native.preparation(
        native.LDC, native.MANIFEST if mounted else None
    )
    gate = native.Instrument(field, pairs)
    bank = []
    for i in range(3):
        for cycles in (0, 1, 2, 4, 8, 16, 32):
            for first in (0, 1):
                drive = wave(cycles, first)
                bank.append([i, cycles, first, *count(gate, i, drive)])
    E = field.classical(gate.kicks, T, watch=gate.seams)[0]
    return dict(
        manifest_sha256=meta["manifest_sha256"],
        plan_sha256=native.sha(HERE / "DESIGN.md"),
        pairs=[list(p["owners"]) for p in pairs],
        ticks=T,
        unit=DIV,
        impulses=np.rint(DIV * E).astype(int).tolist(),
        bank=bank,
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    ap = argparse.ArgumentParser()
    ap.add_argument("--archive-only", action="store_true")
    ap.add_argument("--write", action="store_true")
    opts = ap.parse_args()
    data = collect(not opts.archive_only)
    path = HERE / "records.json"
    if opts.write:
        with path.open("x") as f:
            f.write(json.dumps(data, separators=(",", ":")) + "\n")
    saved = json.loads(path.read_bytes())
    for x, y in zip(data.pop("bank"), saved.pop("bank"), strict=True):
        assert x[:3] == y[:3]
        for a, b in zip(x[3:], y[3:], strict=True):
            np.testing.assert_allclose(a, b, rtol=0, atol=12)
    np.testing.assert_allclose(
        data.pop("impulses"), saved.pop("impulses"), rtol=0, atol=12
    )
    assert data == saved
    print("42 writer histories, 16 simultaneous mask pairs, 9 joint outcomes verified.")
