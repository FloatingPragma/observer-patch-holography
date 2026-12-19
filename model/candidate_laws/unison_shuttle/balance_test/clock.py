"""Likelihood inversion for signs on both sides of measured swaps."""

from hashlib import sha256
from pathlib import Path
import json
import sys

import numpy as np

from . import pairs
from .delivery import ROOTS, HERE

POINT = float(np.log(36000))
CUTOFF = float(np.log(2400))
PAD = 1.0e-10


def load(seed, folder=HERE):
    result = json.loads((folder / "records.json").read_bytes())
    assert result["plan"] == sha256((HERE / "PLAN.md").read_bytes()).hexdigest()
    with np.load(folder / "pairs" / (seed + ".npz"), allow_pickle=False) as table:
        data = dict(table)
    assert pairs.digest(data) == result["histories"][seed]["digest"]
    return data


def count_tail(count, p):
    pmf = np.array([1.0])
    for x in p:
        pmf = np.convolve(pmf, [1 - x, x])
    return float(min(1.0, 2 * pmf[: count + 1].sum(), 2 * pmf[count:].sum()))


def ranges(use):
    change = np.diff(np.r_[0, use.astype(int), 0])
    return [
        [float(pairs.GRID[left]), float(pairs.GRID[right])]
        for left, right in zip(
            np.flatnonzero(change > 0), np.flatnonzero(change < 0), strict=True
        )
    ]


def upper(grid, D):
    """Bound log likelihood on each whole grid interval, allowing aliases."""
    h = pairs.GRID[1] - pairs.GRID[0]
    # Chord error for the observed probability, then log tangent at the
    # middle of this upper chord. Maximize after summing the linear terms.
    slack = (D[:, None] * h) ** 2 / 8 + PAD
    lo, hi = grid[:, :-1] + slack, grid[:, 1:] + slack
    mid = (lo + hi) / 2
    return np.log(mid).sum(0) + abs(((hi - lo) / (2 * mid)).sum(0))


def group(d, mask):
    plus = d["sign"][mask, None] == 1
    p = d["p"][mask]
    assert np.all((p > 0) & (p < 1))
    labels = int(plus.sum())
    observed = np.where(plus, p, 1 - p)
    score = np.log(observed).sum(0)
    nominal = observed[:, 0]
    base = float(np.log(nominal - PAD).sum())
    u = d["exposure"][mask]
    D = (np.pi / 6) * pairs.law.RATIO * u
    grid = d["grid"][mask]
    np.testing.assert_allclose(
        grid[:, [64, 128, 96, 80, 32, 0]],
        p[:, [0, 3, 4, 5, 6, 7]],
        atol=1.0e-11,
        rtol=0,
    )
    good = base - upper(np.where(plus, grid, 1 - grid), D) <= CUTOFF
    return dict(
        n=len(p),
        plus=labels,
        expected=float(p[:, 0].sum()),
        tail=count_tail(labels, p[:, 0]),
        waits=int((d["t"][mask] - d["first"][mask] + 1).sum()),
        exposure=float(u.sum()),
        log_ratio=(score[0] - score[1:]).tolist(),
        ranges=ranges(good),
    ), good


def compare(d):
    results = {}
    keep = np.ones(len(pairs.GRID) - 1, bool)
    q = d["q"]
    for name, mask in dict(
        single=q == 0, positive=q > 0, negative=q < 0, all=abs(q) <= 1
    ).items():
        results[name], ok = group(d, mask)
        keep &= ok
    return dict(**results, common=ranges(keep))


def assess(folder=HERE):
    return dict(
        records=sha256((folder / "records.json").read_bytes()).hexdigest(),
        point=POINT,
        continuous=CUTOFF,
        grid_intervals=len(pairs.GRID) - 1,
        padding=PAD,
        histories={seed: compare(load(seed, folder)) for seed in ROOTS},
    )


def check(folder, audit):
    for seed in ROOTS:
        d = load(seed, folder)
        with np.load(audit / (seed + ".npz"), allow_pickle=False) as table:
            for name in ("t", "i", "j", "q", "first", "sign"):
                np.testing.assert_array_equal(d[name], table[name])
            err = float(np.max(abs(table["p"] - d["p"])))
            assert err < 1.0e-9
            for key in ("u", "v"):
                if key in table:
                    np.testing.assert_allclose(table[key], d[key], atol=1e-9, rtol=0)
        print(seed, len(d["t"]), err, file=sys.stderr)


if __name__ == "__main__":
    folder = Path(sys.argv[1]) if len(sys.argv) > 1 else HERE
    if len(sys.argv) > 2:
        check(folder, Path(sys.argv[2]))
    print(json.dumps(assess(folder), indent=1, allow_nan=False))
