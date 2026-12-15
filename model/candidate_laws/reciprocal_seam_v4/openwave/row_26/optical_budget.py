"""Fresh spin phases, one native crossing and a measured all-trial rate."""

from fractions import Fraction as Q
import json
from math import log
from pathlib import Path

import numpy as np
import sympy as sp

from . import local_ceiling as c
from . import nested_screen as n

OUT = Path(__file__).with_suffix(".json")
RECEIVER = {"GHI": "D", "BFA": "C"}
SIN = (0, 1, 0, -1)
CODE_GAIN = (log(2) + (7 * log(7 / 9) + 2 * log(2 / 9)) / 9) / 2


def code(region):
    """Six times the projected singlet columns, and the access-site swap."""
    w, words, _, _ = n.basis()
    interior = [n.LABELS.index(i) for i in region]
    port = interior[0]
    out = n.LABELS.index(RECEIVER[region])
    X = (words[:, interior] == 0).sum(axis=1)
    _, ids, size = np.unique(
        np.column_stack((np.delete(words, interior, axis=1), X)),
        axis=0,
        return_inverse=True,
        return_counts=True,
    )
    totals = np.zeros((len(size), w.shape[1]), dtype=int)
    ids = ids.ravel()
    np.add.at(totals, ids, w)
    projected = np.zeros_like(w)
    sel = (words[:, interior] != 2).all(axis=1)
    assert np.all(6 % size[ids[sel]] == 0)
    projected[sel] = totals[ids[sel]] * (6 // size[ids[sel]])[:, None]
    swapped = words.copy()
    swapped[:, [port, out]] = words[:, [out, port]]
    powers = 3 ** np.arange(8, -1, -1)
    order = np.searchsorted(words @ powers, swapped @ powers)
    assert np.array_equal(words[order], swapped)
    return projected, X, words[:, out], order


def verify_channel(region):
    """All basis columns, including coherences. No postselection in the totals."""
    projected, x, d, order = code(region)
    full = projected.T @ projected
    assert np.array_equal(
        full,
        6 * sum(op for (k, j, _), op in c.effects(region).items() if (k, j) == (3, 3)),
    )
    branch = projected * (d != 2)[:, None]
    weight = branch.T @ branch
    assert np.array_equal(2 * weight, full)
    # Equal X weights make the four codewords orthogonal on the whole support.
    for label in range(4):
        part = branch[x == label]
        assert np.array_equal(4 * (part.T @ part), weight)
    zero = d == 0
    for ell in range(4):
        phase = (x * ell) % 4
        real = branch * np.array([1, 0, -1, 0])[phase, None]
        imag = branch * np.array(SIN)[phase, None]
        for exposure in (0, 1, -1):
            a = (real - exposure * imag[order])[zero]
            b = (imag + exposure * real[order])[zero]
            p = a.T @ a + b.T @ b
            assert np.array_equal(a.T @ b, b.T @ a)
            assert np.array_equal(
                18 * p, (1 + exposure**2) * (9 + 5 * exposure * SIN[ell]) * weight
            )
    return weight


def probability(region):
    """Weight of the successful branch and its two stationary derivatives."""
    w = n.basis()[0]
    g = w.T @ w
    inv = np.rint(360 * np.linalg.inv(g)).astype(int)
    assert np.array_equal(g @ inv, 360 * n.EYE)
    op = inv @ verify_channel(region)
    (blank, _), _, den = n.preparation()
    real, imag = n.sweep()
    norm = 36 * 360 * 42
    p = Q(int(np.sum(blank * op.T)), norm * den)
    co = (Q(int(np.sum(real * op.T)), 16) - Q(73, 672) * int(op.trace())) / norm
    si = Q(int(np.sum(imag * op.T)), 16 * norm)
    return p, co, si


def invisible():
    """Hold both branch rates while moving one end at a time."""
    w, words, _, _ = n.basis()
    g = w.T @ w
    inv = np.rint(360 * np.linalg.inv(g)).astype(int)
    assert np.array_equal(g @ inv, 360 * n.EYE)
    f = n.sweep()
    ff = n.multiply(f, f)
    cube = n.multiply(ff, f)
    cols = []
    for z, k in ((f[0], 1), (cube[0], 3), (f[1], 1), (ff[1], 2)):
        cols.append(sp.Matrix((42 * z - z.trace() * n.EYE).tolist()) / (42**2 * 16**k))

    def row(effect):
        op = sp.Matrix((inv @ effect).tolist()) / 360
        return [(op * y).trace() for y in cols]

    response = []
    for region in n.REGIONS:
        # Colour-word E independent of the phase instrument.
        a, b, d = (words[:, n.LABELS.index(i)] for i in region)
        score = (a == b).astype(int) + (b == d) + (d == a)
        response.append(row(verify_channel(region)))
        response.append(row(w.T @ (score[:, None] * w)))
    mat = sp.Matrix(response)
    mat[0, :] /= 36
    mat[2, :] /= 36
    inverse = mat.inv()
    directions = {}
    for i, region in enumerate(n.REGIONS):
        y = inverse[:, 2 * i + 1]
        y = y / sum(map(abs, y))
        result = mat * y
        assert result[0] == result[2] == result[3 - 2 * i] == 0
        directions[region] = {
            "coefficients": list(map(str, y)),
            "equal_pair_slope": str(result[2 * i + 1]),
            "shared_slope_nats": round(
                float(result[2 * i + 1]) * (2 * log(2) / 3 + log(3) / 2), 12
            ),
        }
    return directions


def receipt():
    registrations = json.loads(n.OUT.read_text())
    data = {}
    for region in n.REGIONS:
        weights = probability(region)
        data[region] = {
            "receiver": RECEIVER[region],
            "weight_blank_cos_sin": list(map(str, weights)),
            "nats_per_copy_blank_cos_sin": [round(CODE_GAIN * p, 12) for p in weights],
        }
    return {
        "scope": "Fresh messages via supplied colour phases. No physical flux or area calibration.",
        **{
            k: registrations[k]
            for k in ("release", "run", "manifest_sha256", "holders")
        },
        "eligible_zero_rates": [str(Q(9 + 5 * v, 18)) for v in SIN],
        "blank_phase_success_at_most": "22/27",
        "blank_information_deficit_at_least": round(
            (9 * log(3 / 2) + 4 * log(2)) / 27, 12
        ),
        "regions": data,
        "fixed_channel_directions": invisible(),
    }


if __name__ == "__main__":
    OUT.write_text(json.dumps(receipt(), indent=2) + "\n")
