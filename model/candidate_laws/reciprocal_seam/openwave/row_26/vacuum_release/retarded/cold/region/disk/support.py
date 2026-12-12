"""All compact electric streams on a fixed support. Compare work definitions."""

from collections import defaultdict
from functools import cache
from math import gcd
from pathlib import Path
import json
import argparse
from flint import arb, arb_mat, ctx
import numpy as np
from scipy.linalg import eigh
from . import read as d

HERE = Path(__file__).resolve().parent
CUTS = (4, 6, 12)
PERIODS = (192, 384)
SPLIT = [(ell, parity) for ell in range(4) for parity in (1, -1)]


def harmonic(v, ell, parity):
    x, y = v
    result = defaultdict(int)
    for j in range(6):
        w = (2, 1, -1, -2, -1, 1)[(j * ell) % 6]
        result[x, y] += w
        result[y, x] += parity * w
        x, y = -y, x + y
    return dict(result)


def dot(u, v):
    return sum(a * v.get(k, 0) for k, a in u.items())


@cache
def basis(radius, ell, parity):
    # Exact Gram-Schmidt on each orbit. Directions are integer and unnormalized.
    vectors = []
    for group in sorted(d.axes(radius), key=lambda o: d.radius2(*o[0])):
        line = []
        for p in group:
            h = harmonic(p, ell, parity)
            for u in line:
                cross = dot(u, h)
                norm = dot(u, u)
                h = {k: norm * h.get(k, 0) - cross * u.get(k, 0) for k in group}
            scale = gcd(*h.values())
            if scale:
                line.append({k: x // scale for k, x in h.items() if x})
        vectors.extend(line)
    return vectors


def form(kernel, vectors):
    k = len(vectors)
    M = arb_mat(k, k)
    for i, u in enumerate(vectors):
        for j, v in enumerate(vectors[: i + 1]):
            M[i, j] = M[j, i] = sum(
                a * b * kernel(x - s, y - t)
                for (x, y), a in u.items()
                for (s, t), b in v.items()
            )
    return M


def module(r, sector, kernels, size):
    v = basis(r, *sector)
    k = len(v)
    Q, P = [form(ker, v) for ker in kernels[:2]]
    for i, a in enumerate(v):
        for j, b in enumerate(v):
            Q[i, j] /= dot(a, a) * dot(b, b)
    D = arb_mat([[int(i == j) for j in range(size)] for i in range(k)])
    if sector == (0, 1):
        assert all(all(a == 1 for a in u.values()) for u in v)
        Q, P, D = d.local(Q, P, D)
    vals, L, R = (Q * P).eig(left=True, right=True)
    A = D.transpose() * P * R
    B = L * D
    for i, z in enumerate(vals):
        assert z.imag.contains(0) and z.real > arb(1) / 4
        t = 2 * z.real.sqrt()
        g = ((t + 1) / (t - 1)).log() / t
        for j in range(size):
            B[i, j] *= g
    M = A * B
    out = arb_mat(size, size)
    for i in range(size):
        for j in range(size):
            assert M[i, j].imag.contains(0) and M[i, j].real.overlaps(M[j, i].real)
            out[i, j] = M[i, j].real
    return (out + out.transpose()) / (2 * arb.pi() * arb(6).sqrt())


def nominal(r):
    return (sum(map(len, d.axes(r))) * arb(3).sqrt() / (2 * arb.pi())).sqrt()


def chart(x, y):
    return {0: arb(1), 1: -arb(1) / 6}.get(d.radius2(x, y), arb(0))


def positive(M):
    # Symmetric elimination with verified positive pivots.
    n = M.nrows()
    for i in range(n):
        if not M[i, i] > 0:
            return False
        for j in range(i + 1, n):
            factor = M[j, i] / M[i, i]
            for k in range(i + 1, j + 1):
                M[j, k] -= factor * M[k, i]
    return True


def record(matrix, work):
    def approximate(A):
        return np.array([[float(t) for t in row] for row in A.tolist()])

    # Only use double precision to propose a bracket and vectors.
    values, v = eigh(approximate(matrix), approximate(work))
    ends = []
    for j in (0, -1):
        w = arb_mat([[float(t)] for t in v[:, j]])
        den = (w.transpose() * work * w)[0, 0]
        assert den > 0
        z = (w.transpose() * matrix * w)[0, 0] / den
        assert float(z.rad()) < 1.0e-12
        ends.append(dict(estimate=float(z), stream=v[:, j].tolist()))
    lo = int(np.floor(values[0] * 10**6)) - 1
    hi = int(np.ceil(values[-1] * 10**6)) + 1
    assert positive(work * hi - matrix * 10**6)
    assert positive(matrix * 10**6 - work * lo)
    return dict(lower=lo / 1.0e6, upper=hi / 1.0e6, ends=ends)


def group(kernels, sector, cuts):
    s, a, b = cuts
    v = basis(s, *sector)
    assert basis(a, *sector)[: len(v)] == basis(b, *sector)[: len(v)] == v
    first = module(a, sector, kernels, len(v))
    second = module(b, sector, kernels, len(v))
    r, t = nominal(a), nominal(b)
    pair = (second * t - first * r) / (t * t - r * r)
    return dict(
        size=len(v),
        phase=record(pair, form(kernels[2], v)),
        local=record(pair, form(chart, v)),
    )


def trial(n, cuts=CUTS):
    kernels = d.kernels(n, cuts[2], price=True)
    result = {}
    for ell, parity in SPLIT:
        if ell in (1, 2) and parity == -1:
            continue
        if basis(CUTS[0], ell, parity):
            result[f"{ell},{parity}"] = group(kernels, (ell, parity), cuts)
    return result


def run(wider=False):
    with ctx.workdps(165 if wider else 120):
        return {str(n): trial(n, (4, 8, 16) if wider else CUTS) for n in PERIODS}


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--verify", action="store_true")
    p.add_argument("--wider", action="store_true")
    opts = p.parse_args()
    obj = run(opts.wider)
    if opts.verify:
        original = json.loads(
            (HERE / ("wider.json" if opts.wider else "support.json")).read_text()
        )
        assert obj.keys() == original.keys()
        for period, blocks in obj.items():
            assert blocks.keys() == original[period].keys()
            for sector, r in blocks.items():
                for method in ("local", "phase"):
                    for edge in ("lower", "upper"):
                        assert r[method][edge] == original[period][sector][method][edge]
        print("Verified interval bounds for the complete electric support.")
    else:
        print(json.dumps(obj, indent=2, allow_nan=False))
