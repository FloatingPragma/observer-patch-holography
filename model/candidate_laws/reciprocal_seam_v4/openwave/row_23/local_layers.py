"""Two initial centre scores from one holder's repeated ordinary labels."""

from functools import cache
import json
from pathlib import Path

from flint import fmpz_mat, nmod_mat
import numpy as np

from . import local_total as local, neutral_stress as stress

n = stress.nb
OUT = Path(__file__).with_suffix(".json")
TIMES = ("13456", "23456", "023456", "123456", "0123456")
TARGET = stress.frame(1)[0][2:4]


@cache
def matches():
    diagonal = np.einsum("ia,ib->iab", n.ID, n.ID)
    ops = np.array([*n.basis([0, 1, 4, 5]), *diagonal, *n.P])
    w = np.concatenate([n.pull(u, ops) for u in [n.ID, n.B, n.F]])
    return (w + w[:, ::-1, ::-1]) / 2


def ranks(site, last, reads):
    paths = [local.effects(site, t) for t in local.schedules(last, reads)]
    m = local.columns(np.concatenate([matches(), *paths, TARGET]))
    return [fmpz_mat(m.tolist()[:-2]).rank(), m.rank()]


@cache
def panel():
    return {key: local.effects(3, tuple(map(int, key))) for key in TIMES}


@cache
def rule():
    a = local.columns(np.concatenate([matches(), *panel().values()]))
    target = local.columns(TARGET).transpose()
    # Gram solve for least-norm coefficients. Only pivot selection uses a prime.
    gram = a.transpose() * a
    red, r = nmod_mat(gram.tolist(), 10007).rref()
    ix = [next(j for j, x in enumerate(row) if x) for row in red.tolist()[:r]]
    g = fmpz_mat([[gram[i, j] for j in ix] for i in ix])
    z = g.solve(fmpz_mat([target.tolist()[i] for i in ix]))
    scores = fmpz_mat([[row[i] for i in ix] for row in a.tolist()]) * z
    assert a.transpose() * scores == target
    ans = {}
    k = len(matches())
    for key, x in panel().items():
        ans[key] = np.array(
            [[float(scores[i, j]) for j in range(2)] for i in range(k, k + len(x))]
        )
        k += len(x)
    return ans


def records(delta):
    return {t: np.einsum("aij,ji->a", ops, delta).real for t, ops in panel().items()}


def infer(p):
    return sum(p[t] @ r for t, r in rule().items())


def dipole():
    a, b, c = n.ID[[0, 2, 4]]
    return 0.5j * (np.outer(a, b - c) - np.outer(b - c, a))


def report():
    d = dipole()
    hist = records(d)
    spans = sum(np.ptp(s, axis=0) for s in rule().values())
    return dict(
        through_five=[ranks(i, 5, 6) for i in (1, 2, 3)],
        through_six_three_reads=[ranks(i, 6, 3) for i in (1, 2, 3)],
        four_reads_centre=ranks(3, 6, 4),
        range_sums=spans.tolist(),
        delta_q=infer(hist).tolist(),
        scores={k: v.tolist() for k, v in rule().items()},
        contrasts={k: v.tolist() for k, v in hist.items()},
    )


if __name__ == "__main__":
    OUT.write_text(json.dumps(report(), indent=2) + "\n")
