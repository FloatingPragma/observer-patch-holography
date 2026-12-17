"""Tomography of observer comparisons by a single six-letter word.

One registered +1 guest visits the six neutral holders at 1235. Each of
two homes on separate copies keeps only a local word in {0,1,4}^6.
The report concerns the probability law across repeat preparations.
"""

import json
from functools import cache
from math import isqrt

import numpy as np
from flint import acb, ctx, fmpz_mat

from ...openwave.row_26 import probe_guide as guide
from ...openwave.row_26 import probe_rank
from ...openwave.row_27 import visitor_balance
from . import registration, rim_time

HERE = registration.HERE
ENTRY = "1235"
PARENT = 3
HOMES = (6, 0)  # visitor and slot 1, zero based in the stopped layout
GAP = 3  # periods per reading, each period has three local writes
LETTERS = (0, 1, 4)
SCALE = 2**50
LIMB = 2**25
DEN = 2**34
I, J = np.triu_indices(20, 1)


@cache
def apparatus(mounted=False):
    sheet = guide.registration(mounted)[ENTRY]
    neutral, edges = sheet
    station = edges[PARENT, 0][0]
    book = visitor_balance.report()
    assert book["manifest"] == rim_time.MANIFEST
    account = book["entries"][ENTRY][str(PARENT)]
    assert account["visitor"] == station
    sector, layers, initial, labels = guide.open_guide(sheet, [PARENT], [1])
    assert len(layers) == 3 and labels.shape == (140, 7)
    names = [*neutral, station]
    assert np.all((labels == 1).sum(axis=1) == 1)
    assert np.array_equal(initial.T @ initial, np.eye(20))
    assert sector.exterior[sector.owners.index(station)] == 1
    source = {
        "release": "20261203-electric-seams-v1",
        "campaign": "20261213-v4-r13952-01",
        "seed": 2026120202,
        "entry": ENTRY,
        "manifest_sha256": book["manifest"],
        "priority_sha256": guide.PIN,
        "guide_sha256": registration.digest(guide.guide.OUT),
        "holders": names,
        "balance": account,
        "layers": layers,
        "active_flux_at_launch": 0,
    }
    return source, sector, initial, labels


def calibrated_period():
    _, s, _, _ = apparatus()
    u = np.eye(140, dtype=complex)
    for gate in guide.gates(s):
        u = guide.advance(gate, u)
    return u


def constrained_step(periods=GAP):
    """Enclose one or more three-write periods on the fixed sector."""
    s = apparatus()[1]
    # Use the full matrix only once. Arb checks the propagation of every
    # unit column with complex interval arithmetic, including electric waits.
    size = len(s.words)
    with ctx.workprec(140):
        seq = list(probe_rank.updates(s))
        v = [[acb(int(i == j)) for j in range(size)] for i in range(size)]
        for wait, pairs in seq * periods:
            v = [[u * z for z in row] for u, row in zip(wait, v, strict=True)]
            for pairs_now in pairs:
                v = [
                    [a * x + b * y for x, y in zip(row, v[m], strict=True)]
                    for row, (m, a, b) in zip(v, pairs_now, strict=True)
                ]

        def quantize(a):
            x = a * SCALE
            j = round(float(x))
            assert abs(x - j) < 1
            return j

        r = np.array([[quantize(a.real) for a in row] for row in v], dtype=np.int64)
        i = np.array([[quantize(a.imag) for a in row] for row in v], dtype=np.int64)
    return np.block([[r, -i], [i, r]])


def fixed_product(x, y):
    """Entrywise floor of xy/2^50, integral contractions with two limbs."""
    assert x.dtype == y.dtype == np.int64 and x.shape[-1] <= 280
    assert max(np.abs(x).max(), np.abs(y).max()) <= 2 * SCALE
    # Every unscaled product sum is at most 280 * (2*2^25)^2 < 2^61.
    a, b = np.divmod(x, LIMB)
    c, d = np.divmod(y, LIMB)
    c = np.ascontiguousarray(c.swapaxes(-1, -2)).swapaxes(-1, -2)
    d = np.ascontiguousarray(d.swapaxes(-1, -2)).swapaxes(-1, -2)
    return (a @ c) + ((a @ d) + (b @ c) + (b @ d) // LIMB) // LIMB


def effects(step, k, *, binary=False):
    """Dual Hermitian coordinates of all word effects in integers / SCALE."""
    _, _, start, seats = apparatus()
    # Last two indices are (Re rows then Im rows) and launch column.
    v = np.concatenate([start.real, start.imag], axis=0).astype(np.int64)[None] * SCALE
    masks = np.tile((seats[:, k] == np.array(LETTERS)[:, None]), 2)
    if binary:
        # The two neutral alternatives remain coherent within a miss.
        masks = np.stack([~masks[1], masks[1]])
    assert masks.sum(axis=0).min() == masks.sum(axis=0).max() == 1
    count = 8 if binary else 6
    schedule = step if isinstance(step, tuple) else (step,) * count
    assert len(schedule) == count
    for gate in schedule:
        u = fixed_product(gate, v)
        v = (u[:, None] * masks[None, :, :, None]).reshape(-1, 280, 20)
    # K^* K in real coordinates, first twenty columns. Floored components.
    left = np.concatenate([v, np.concatenate([-v[:, 140:], v[:, :140]], 1)], 2)
    z = fixed_product(left.transpose(0, 2, 1), v)
    a, b = z[:, :20], z[:, 20:]
    return np.column_stack(
        [a.diagonal(axis1=1, axis2=2), 2 * a[:, I, J], 2 * b[:, I, J]]
    )


def coordinates(mat):
    """The calibration basis only. No launch coordinates enter a decoder."""
    return np.concatenate(
        (
            mat.diagonal(axis1=-2, axis2=-1).real,
            mat[..., I, J].real,
            mat[..., I, J].imag,
        ),
        -1,
    )


def dual(mat):
    out = coordinates(mat)
    out[..., 20:] *= 2
    return out


def inverse_estimate(rows):
    return np.rint(np.linalg.pinv(rows / SCALE) * DEN).astype(np.int64)


def certificate(rows, back):
    """Exact Frobenius residual plus analytic enclosure of the detector."""
    assert rows.shape == (729, 400) and back.shape == (400, 729)
    return enclose_inverse(rows, back, 18100 * 54)


def enclose_inverse(rows, back, scaled_error):
    """Bound the residual for any tall dyadic table."""
    m, n = rows.shape
    assert back.shape == (n, m) and n <= m
    product = fmpz_mat(back.tolist()) * fmpz_mat(rows.tolist())
    residual2 = sum(
        (int(product[i, j]) - int(i == j) * DEN * SCALE) ** 2
        for i in range(n)
        for j in range(n)
    )
    bound = isqrt(sum(int(v) ** 2 for v in back.flat)) // DEN + 1
    budget = 10**9
    raw = 1 + isqrt(budget**2 * residual2) // (SCALE * DEN)
    total = raw + 1 + (budget * bound * scaled_error) // SCALE
    assert total < budget
    return {
        "inverse_norm_upper": bound,
        "integer_residual_billionths": raw,
        "total_residual_billionths": total,
        "inverse_gain_upper": 1 + (bound * budget) // (budget - total),
    }


def prove(mounted=False):
    src, _, _, _ = apparatus(mounted)
    step = constrained_step()
    panels = []
    for k in HOMES:
        rows = effects(step, k)
        proof = certificate(rows, inverse_estimate(rows))
        panels.append({"observer": src["holders"][k], **proof})
    return {
        "source": src,
        "local_writes": [3 * GAP * i for i in range(1, 7)],
        "words": 3**6,
        "linear_comparisons_including_normalization": 400,
        "panels": panels,
    }


if __name__ == "__main__":
    import sys

    print(json.dumps(prove("--mounted" in sys.argv), indent=1))
