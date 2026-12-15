"""Coherent three-charge separation at a fixed sweep fringe and terminal electric price."""

import json
from itertools import product
from pathlib import Path

from flint import acb, arb, ctx
import numpy as np
from scipy.sparse import csr_matrix, diags, eye
from scipy.sparse.linalg import splu

from . import triple_packet as launch

OUT = Path(__file__).with_suffix(".json")
LOW, HIGH = launch.work_order.START, launch.work_order.END
WIDTH = HIGH - LOW + 1
MIN_GAP = 57
Z = (-4 + 3j) / 5
RATES = np.array(launch.SLOPES)
CENTRE = 5601


def step(d):
    """Electric rung change to the exchanged word. Strip the output electric phase."""
    g, half = arb.pi() / 4, arb(d) / 216
    h = (g * g + half * half).sqrt()
    u, t = acb(h.cos(), half * h.sin() / h), acb(0, g * h.sin() / h)
    a, b = acb(0, -g - half).exp(), acb(0, -g + half).exp()
    return a * u, a * t, b * t, b * u.conjugate()


def rounded(interval):
    z = complex(interval)
    assert abs(interval - acb(z)) < 1e-15
    return z


def one(rate, slots):
    p = np.array(
        [
            rounded(acb(0, -arb(rate) * (j - 221) / 108).exp())
            for j in range(LOW, HIGH + 1)
        ]
    )
    a, b, c, d = map(rounded, step(rate))
    out = np.eye(WIDTH, dtype=complex)
    for t in range(7):
        j = np.flatnonzero(slots[LOW:HIGH] == t)
        x, y = out[j], out[j + 1]
        out[j], out[j + 1] = a * x + b * y, c * x + d * y
        out *= p[:, None]
    return out


def layouts(price, width):
    # Solve for the middle position, one exact integer level at a time.
    x, z = np.triu_indices(WIDTH, k=2 * MIN_GAP)
    x, z = x + LOW, z + LOW
    choices = []
    for d in range(price - width, price + width + 1):
        v = 5 * (x - 221) + 9 * (z - 221) - d
        y = v // 21 + 221
        keep = (v % 21 == 0) & (x + MIN_GAP <= y) & (y + MIN_GAP <= z)
        choices.append(np.stack([x[keep], y[keep], z[keep]], axis=1))
    return np.vstack(choices)


def compressed(places, price, guides, width):
    """Entries from disjoint causal ranges. Lookup only affordable displacements."""
    p = (places - LOW).T
    codes = np.ravel_multi_index(p, (WIDTH,) * 3)
    order = np.argsort(codes)
    index = codes[order]
    assert np.all(np.diff(index) > 0)
    phase = rounded(acb(0, arb(7) * price / 108).exp())
    rows, cols, values = [], [], []
    for delta in product(range(-7, 8), repeat=3):
        if abs(RATES @ delta) > 2 * width:
            continue
        q = p + np.array(delta)[:, None]
        i = np.flatnonzero((q.min(axis=0) >= 0) & (q.max(axis=0) < WIDTH))
        required = np.ravel_multi_index(q[:, i], (WIDTH,) * 3)
        j = order[np.minimum(np.searchsorted(index, required), len(index) - 1)]
        ok = codes[j] == required
        i, j = i[ok], j[ok]
        val = np.full(len(i), phase)
        for r, g in zip(p, guides, strict=True):
            val *= g[r[j], r[i]]
        rows.append(j)
        cols.append(i)
        values.append(val)
    compressed = csr_matrix(
        (np.concatenate(values), (np.concatenate(rows), np.concatenate(cols))),
        shape=(len(index),) * 2,
    )
    compressed.eliminate_zeros()
    return compressed


def certify(matrix, ceiling):
    """Positive Gram certificate, checked independently of the factorization method."""
    score = Z * matrix
    difference = (
        ceiling * eye(matrix.shape[0], format="csc") - (score + score.conj().T) / 2
    )
    lu = splu(
        difference,
        permc_spec="MMD_AT_PLUS_A",
        diag_pivot_thresh=0,
        options={"SymmetricMode": True, "Equil": False},
    )
    factor = lu.L[lu.perm_r, :]
    weights = lu.U.diagonal().real
    assert matrix.shape[0] < 10000
    assert min(weights) > 0 and max(weights) < 1
    assert np.sum(abs(factor.data) ** 2) < 14000
    defect = factor @ diags(weights) @ factor.conj().T - difference
    assert np.linalg.norm(defect.data) < 1e-10


def control(price, guides):
    x = (4, 267, 449) if price == 4 else (221, 319, 449)
    y = (x[0] + 1, *x[1:])
    sites = np.array([x, y])
    assert np.array_equal((sites - 221) @ RATES - price, [-3, 2])
    u = compressed(sites, price, guides, 3)
    state = np.sqrt([0.4, 0.6]) * [1, (3 - 4j) / 5]

    def score(v):
        return round(float((Z * np.vdot(v, u @ v)).real), 10)

    return dict(
        sites=sites.tolist(),
        score=score(state),
        reversed_score=score(state * [1, -1]),
    )


def read():
    _, slots, manifest = launch.work_order.chart()
    result = dict(manifest=manifest, min_gap=MIN_GAP)
    with ctx.workdps(50):
        # No edge can pass a label out and back in one sweep.
        touch = acb(1)
        for d in (-5, 32, -24, 9):
            touch *= step(d)[0]
        target = (acb(-4, 3) * touch / 5).real
        assert 0.20350 < target < 0.20352 and abs(touch) > 0.25158
        result["touch_score"] = round(float(target), 10)
        gs = [one(int(r), slots) for r in RATES]
        for price, rad in [(4, 0.209), (-3, 0.200)]:
            counts = []
            for width, cut in enumerate([0.04, 0.156, 0.19]):
                pos = layouts(price, width)
                mat = compressed(pos, price, gs, width)
                if width == 0:
                    sums = (abs(mat).sum(axis=0).A1 + abs(mat).sum(axis=1).A1) / 2
                    assert sums.max() < rad - 1e-5
                certify(mat, cut)
                counts.append(len(pos))
            result[str(CENTRE + price)] = dict(
                counts=counts,
                exact_modulus_upper=rad,
                score_upper=[0.04001, 0.15601, 0.19001],
                wider=control(price, gs),
            )
    return result


if __name__ == "__main__":
    OUT.write_text(json.dumps(read(), indent=2) + "\n")
