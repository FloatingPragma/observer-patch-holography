"""Two-copy readout with and without retention of D's colour at the final contact."""

import json
from functools import cache
from itertools import product
from pathlib import Path

import numpy as np

from . import rim_shift as r

OUT = Path(__file__).with_suffix(".json")
ODD = (None, 0, 1 / 6, 1 / 3, 1 / 2, 1)


@cache
def pairs():
    w = r.words()
    left = np.flatnonzero(w[:, 2] == 1)
    right = w[left].copy()
    right[:, 2] = 2
    d = right[:, 3]
    return left, r.indices(right), (d == 1).astype(int) - (d == 2)


def readings(a):
    """Given amplitudes at 11, pull back D's dephased reading by one CD visit."""
    left, right, eta = pairs()
    z = a[left].conj()
    b = a[right]
    carm = np.einsum("xji,xjk->jik", z, b)
    extra = np.einsum("xji,xjk->jik", z, b * eta[:, None, None])
    return 2 * carm.real, carm.real - extra.imag


@cache
def masks(cut):
    # Sites outside these sets have no effect on either mean.
    assert cut in (1, 6)
    sites = r.m.INDEX + ([6, 7] if cut == 1 else [4, 6])
    patterns = np.array(list(product([1, -1], repeat=len(sites))))
    a = r.step(r.initial(), 1, cut)
    bases = np.where(r.words()[:, sites] == 1, 1, 0)
    ops = np.stack(list(map(r.operator, ODD)))
    heard = []
    for pattern in patterns:
        sign = (-1) ** (bases @ (pattern < 0))
        x = r.step(a * sign[:, None, None], cut, 11)
        c, d = readings(x)
        later = r.read(r.step(x, 11, 12))
        heard.append(np.einsum("wjab,pab->pwj", np.stack([c, d, later]), ops))
    return patterns, np.moveaxis(np.array(heard), 0, -1)


def compare(cut):
    pats, bank = masks(cut)
    xs = pats[:, :5]
    # The C contribution is linear in these five signs.
    target = 1 - r.D2 / 8
    # D trial chooses uniform signs on all sites except the shared index.
    onehot = (1 + xs) / len(xs)
    result = []
    for p, (c, d, later) in zip(ODD, bank, strict=True):
        coeff = c @ xs / len(xs)
        left = coeff @ target
        d_one = d @ onehot
        local = c @ onehot / 2
        mean = (left * d_one).sum(axis=1) / 5
        control = (left * local).sum(axis=1) / 5
        assert min(abs(c[:, 0])) > 1e-3 and min(abs(d[:, 0])) > 1e-3
        # C12 check keeps all sites outside ABCDF unchanged at the marked cut.
        subset = np.flatnonzero((pats[:, 5:] == 1).all(1))
        old = later[:, subset]
        single = old[:, [16, 8, 4, 2, 1]]
        model = old[:, [0]] + (single - old[:, [0]]) @ ((1 - xs[subset]) / 2).T
        result.append(
            dict(
                odd=p,
                c11_nonadditivity=float(abs(c - coeff @ xs.T).max()),
                c12_nonadditivity=float(abs(old - model).max()),
                idle_C=c[:, 0].tolist(),
                idle_D=d[:, 0].tolist(),
                max_twirl_idle_defect=float(abs(d[:, 0] - c[:, 0] / 2).max()),
                max_twirl_selector_defect=float(abs(d_one - local).max()),
                product_twirl=mean.tolist(),
                product_reset=control.tolist(),
                self_twirl=(8 * (1 - 5 * mean / (c[:, 0] * d[:, 0]))).tolist(),
                self_reset=(8 * (1 - 10 * control / c[:, 0] ** 2)).tolist(),
            )
        )
    return dict(phase_cut=cut, panels=result)


def report():
    return dict(
        scope="Independent copies, C at 11 and D at 12. Two different instruments on D.",
        manifest_sha256=r.m.reg.DIGEST,
        receivers=[compare(1), compare(6)],
    )


if __name__ == "__main__":
    print(json.dumps(report(), indent=2))
