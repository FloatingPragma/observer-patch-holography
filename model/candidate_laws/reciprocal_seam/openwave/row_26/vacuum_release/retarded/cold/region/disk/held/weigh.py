"""Weigh a compact stationary field with two surveys independent of the drive."""

from collections import defaultdict
from functools import cache
from pathlib import Path
import argparse
import json

from flint import arb, arb_mat, ctx

from .. import support as s
from .. import read as d

HERE = Path(__file__).resolve().parent
CUTS = (8, 16)
STEPS = d.orbit(1, 0)


def laplace(v):
    out = defaultdict(int)
    for (x, y), a in v.items():
        out[x, y] += 6 * a
        for u, w in STEPS:
            out[x + u, y + w] -= a
    return {p: a for p, a in out.items() if a}


def magnetic(k):
    # k represents H/6 or H times the free frequency correction over six.
    @cache
    def energy(x, y):
        return (6 * k(x, y) - sum(k(x + i, y + j) for i, j in STEPS)) / 2

    return energy


def survey(r, sector, kernels, fields):
    v = s.basis(r, *sector)
    Q, P = [s.form(ker, v) for ker in kernels[:2]]
    norms = [s.dot(a, a) for a in v]
    for i, a in enumerate(norms):
        for j, b in enumerate(norms):
            Q[i, j] /= a * b
    # q differences use means, fluxes use sums. Both arms see the
    # same signed displacement, including the half-step correction.
    assert all(sum(b.values()) == 0 for b in fields)
    U = arb_mat([[s.dot(a, b) for b in fields] for a in v])
    D = arb_mat(U)
    for i, a in enumerate(norms):
        for j in range(len(fields)):
            D[i, j] /= a
    if sector == (0, 1):
        assert all(set(a.values()) == {1} for a in v)
        Q, P, D = d.local(Q, P, D)
        U = arb_mat(U.tolist()[:-1])
    # Polarization of the existing displacement reader. Both blocks
    # restricted to the disk before computing the thermal generator.
    n = len(fields)
    pairs = [(i, j) for i in range(n) for j in range(i)]
    T = arb_mat(
        [
            [int(i == j) for j in range(n)] + [int(i in w) for w in pairs]
            for i in range(n)
        ]
    )
    values = d.slope(Q, P, -(D * T) / 2, (U * T) * 3)
    mat = arb_mat(n, n)
    for i in range(n):
        mat[i, i] = values[i]
    for (i, j), y in zip(pairs, values[n:], strict=True):
        mat[i, j] = mat[j, i] = (y - values[i] - values[j]) / 2
    return mat / (18 * arb.pi() * arb(6).sqrt())


def group(kernels, sector):
    v = s.basis(3, *sector)
    fields = [laplace(x) for x in v]
    first, second = [survey(r, sector, kernels, fields) for r in CUTS]
    a, b = map(s.nominal, CUTS)
    pair = (second * b - first * a) / (b**2 - a**2)
    work = s.form(magnetic(s.chart), v)
    phase = s.form(magnetic(kernels[2]), v)
    loss = second - first
    result = dict(
        size=len(v),
        local=s.record(pair, work),
        free=s.record(pair, phase),
        loss_over_first=s.record(loss, first),
    )
    if sector == (0, 1):
        assert v[0] == {(0, 0): 1}
        result["single"] = {
            name: float(obj[0, 0])
            for name, obj in dict(
                work=work, phase=phase, from_disks=pair, smaller=first, larger=second
            ).items()
        }
    return result


def trial(n):
    kernels = d.kernels(n, CUTS[1], price=True)
    return {
        f"{ell},{parity}": group(kernels, (ell, parity))
        for ell, parity in s.SPLIT
        if (ell not in (1, 2) or parity == 1) and s.basis(3, ell, parity)
    }


def run():
    with ctx.workdps(165):
        return {str(n): trial(n) for n in s.PERIODS}


def verify(obj, saved):
    assert saved.keys() == obj.keys()
    for period, blocks in obj.items():
        assert blocks.keys() == saved[period].keys()
        for sector, r in blocks.items():
            ref = saved[period][sector]
            assert r["size"] == ref["size"]
            for k, v in r.get("single", {}).items():
                assert abs(v - ref["single"][k]) < 1e-12
            for method in ("local", "free", "loss_over_first"):
                for edge in ("lower", "upper"):
                    assert r[method][edge] == ref[method][edge]


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--verify", action="store_true")
    if p.parse_args().verify:
        verify(run(), json.loads((HERE / "readings.json").read_text()))
        print("Verified the three interval bounds on every supported drive.")
    else:
        print(json.dumps(run(), indent=2, allow_nan=False))
