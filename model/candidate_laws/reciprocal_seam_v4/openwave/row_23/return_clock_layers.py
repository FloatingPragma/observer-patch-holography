"""Two independently randomized branch coins and the exact visible cosine count."""

from fractions import Fraction
import json
from pathlib import Path

from flint import fmpz_mat, nmod_mat
import numpy as np

from ..row_26 import layer_current as lc

OUT = Path(__file__).with_suffix(".json")


def realify(x):
    z = np.block([[x.real, -x.imag], [x.imag, x.real]])
    assert np.array_equal(z, z.astype(int))
    return fmpz_mat(z.astype(int).tolist())


def closure(d):
    """Return the monic cyclic polynomial of 128 cos and initial moments."""
    v = realify(8 * lc.n.F)
    w = v.transpose()
    z = realify(2 * d)
    assert v * w == fmpz_mat((64 * np.eye(40, dtype=int)).tolist())
    rows = [z.entries()]
    for _ in range(71):
        z = v * z * w + w * z * v
        rows.append(z.entries())
    # Modular pivots prove independence. Verify the closing row over Z.
    basis = fmpz_mat(rows[:-1])
    reduced, rank = nmod_mat(basis, 1000000007).rref()
    assert rank == 71
    ids = [
        next(j for j in range(reduced.ncols()) if reduced[i, j]) for i in range(rank)
    ]
    system = fmpz_mat([[row[j] for row in rows[:-1]] for j in ids])
    answer = system.solve(fmpz_mat([[rows[-1][j]] for j in ids]))
    a = [int(q) for q in answer.entries()]
    assert fmpz_mat([a]) * basis == fmpz_mat([rows[-1]])
    moments = [int(x) for x in (basis * fmpz_mat([rows[0]]).transpose()).entries()]
    assert moments[0] == 8
    return [-x for x in a] + [1], moments


def mass(poly, moments, x):
    """Evaluate the projector p(T)/((T-x)p'(x)) by polynomial division."""
    q = [0] * len(moments)
    q[-1] = poly[-1]
    for j in reversed(range(1, len(q))):
        q[j - 1] = poly[j] + x * q[j]
    if poly[0] + x * q[0]:
        return Fraction(0)
    return Fraction(
        sum(a * m for a, m in zip(q, moments, strict=True)),
        moments[0] * sum(c * x**j for j, c in enumerate(q)),
    )


def report():
    refs = np.stack([lc.prepare(1), lc.prepare(-1)])
    d = refs[0] - refs[1]
    assert np.trace(d @ d) == 1
    poly, moments = closure(d)
    rows = []
    launch = refs
    for k in range(4):
        rates = np.einsum("aij,bji->ab", refs, launch)
        assert np.array_equal(rates, rates.real)
        c = rates[0, 0] - rates[0, 1] - rates[1, 0] + rates[1, 1]
        rows.append(dict(sweeps=k, rates=rates.real.tolist(), contrast=float(c.real)))
        launch = lc.n.F @ launch @ lc.n.F.conj().T
    return dict(
        source="../row_26/layer_current.json",
        order="terminal signs +,- by launch signs +,-",
        returns=rows,
        visible_cosines=len(poly) - 1,
        weights_at_cosine={
            str(x): str(mass(poly, moments, 128 * x)) for x in (-1, 0, 1)
        },
    )


if __name__ == "__main__":
    OUT.write_text(json.dumps(report(), indent=2) + "\n")
