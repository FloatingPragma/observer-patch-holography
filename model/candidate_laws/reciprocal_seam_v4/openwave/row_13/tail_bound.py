"""Two full sweep delays and neutral sector weights versus their joint reading."""

import json
from hashlib import sha256
from math import lcm
from pathlib import Path

import numpy as np
from flint import arb, ctx, fmpz_mat

from . import phase_bands as p

OUT = Path(__file__).with_suffix(".json")
# Ordered supports of W. The last rank indexes the six orthogonal columns.
PACKETS = {
    "N": (
        "LCCLCCUCC",
        [4, 7, 9, 9, 7, 4],
        [
            [32, 36, 39],
            [64, 70, 76],
            [100, 107, 115],
            [161, 172, 181],
            [206, 221, 236],
            [256, 271, 286],
            [328, 329],
            [352, 368, 383],
            list(range(406, 412)),
        ],
    ),
    "P": (
        "LCCUCCUCC",
        [4, 7, 8, 7, 4],
        [
            [32, 37, 42],
            [65, 72, 79],
            [103, 110, 119],
            [161],
            [181, 197, 206],
            [230, 244, 255],
            [299, 300, 301],
            [324, 339, 353],
            list(range(374, 380)),
        ],
    ),
}


def gram(entries, unit, c):
    """Return the matrix of three pairs, certifying its margin with integer minors."""
    powers = [sum(a * b for a, b in zip(c, c[j:], strict=False)) for j in range(3)]
    den = lcm(*powers, 100) * unit
    m = np.zeros((6, 6, 2), dtype=np.int64)
    for j, a in enumerate(entries, 1):
        for i in range(3 - j):
            z = np.asarray(a) * ((den // unit) * powers[0] // powers[j])
            m[2 * i : 2 * i + 2, 2 * (i + j) : 2 * (i + j) + 2] = z
    m += m.transpose(1, 0, 2) * [1, -1]
    re, im = m.transpose(2, 0, 1)
    re += np.eye(6, dtype=np.int64) * den
    hard = np.block([[re, -im], [im, re]]) - (den // 100) * np.eye(12, dtype=np.int64)
    assert all(fmpz_mat(hard[:i, :i].tolist()).det() > 0 for i in range(1, 13))
    return (re + 1j * im) / den


def packet(side, slots):
    order, c, sites = PACKETS[side]
    q = [{"C": 1, "L": -3, "U": 0}[a] for a in order]
    jumps = np.diff(np.cumsum([-sum(q), *q]) ** 2).tolist()
    spans = []
    for seq in (range(28), range(-1, -29, -1)):
        a, b = np.array([(x[0], x[-1]) for x in sites]).T
        for t in seq:
            assert a[0] > 0 and b[-1] < 455
            a -= slots[a - 1] == t % 7 + 1
            b += slots[b] == t % 7 + 1
        spans.append((a.copy(), b.copy()))
    lo = np.minimum(spans[0][0], spans[1][0])
    hi = np.maximum(spans[0][1], spans[1][1])
    assert min(lo[1:] - hi[:-1]) >= 2 and min(lo[0], 455 - hi[-1]) >= 22
    assert min(lo[j] - hi[j - 1] for j in [3, 6]) >= 25
    weights = []
    with ctx.workprec(180):
        for x, b in zip(sites[:-1], jumps[:-1], strict=True):
            if b == 0:
                continue
            rows = [p.diagonal(slots, b, i, len(weights) + 1) for i in x]
            assert all(
                r.intersection(x) == {i} for i, (_, r) in zip(x, rows, strict=True)
            )
            z = [r[0] for r in rows]
            a = [(z[i - 2].conjugate() * z[i - 1]).imag for i in range(3)]
            w = [v / sum(a) for v in a]
            assert abs(sum(a)) > arb("1e-20") and min(w) > arb(".06")
            weights.append([round(float(h) * 10**10) for h in w])
    assert len(weights) == len(c) + 1
    return {
        "order": order,
        "coefficients": c,
        "sites": sites,
        "jumps": jumps,
        "support": np.stack((lo, hi), axis=1).tolist(),
        "triangle_weights_1e10": weights,
    }


def contrast(side, slots):
    path = p.pair.N_PHASE if side == "N" else p.pair.P_PHASE
    data, lines = p.pair.lines(side, json.loads(path.read_bytes()))
    g, _ = p.pair.t.f.panel(side)
    x = lines.reshape(-1, 2)
    v = x.copy()
    for t in range(1, 8):
        if t == 3:  # Just the outward upper term from the otherwise closed ten.
            v[data[0][:, 0].repeat(5) != 4] = 0
        v = g.layer(np.flatnonzero(slots[-9:] == t)) @ v
    d = (1 + 1j) * (x.conj().T @ v)
    return (d.conj().T - d) / (2j)


def report():
    prior = json.loads(p.OUT.read_bytes())
    _, slots = p.old.chart()
    r = {
        "manifest": prior["manifest"],
        "phase_bands_sha256": sha256(p.OUT.read_bytes()).hexdigest(),
    }
    for side in "NP":
        row = packet(side, slots)
        gram(prior[side]["input_real_imag"], prior["unit"], row["coefficients"])
        probes = p.pair.t.f.cuts.s.probes()
        d = contrast(side, slots)
        hits = np.diag(probes.conj().T @ d @ probes).real
        row["joint_contrast_1e9"] = np.rint(hits * 1e9).astype(int).tolist()
        r[side] = row
    return r


if __name__ == "__main__":
    print(json.dumps(report(), indent=2))
