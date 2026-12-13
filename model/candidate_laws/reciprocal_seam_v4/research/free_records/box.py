"""Finite open paths, using the no-passing reduction of the same local exchanges."""

import argparse
from functools import cache
from itertools import combinations
import json
from pathlib import Path

import numpy as np
from scipy.sparse import coo_matrix, diags
from scipy.sparse.linalg import eigsh

from ...runner import check
from ..continuous_repair.law import G, PHASE_DENOMINATOR as DEN
from ..tie_code.path import path, prefix, source


def cli(run, filename, *, verify=check):
    if not __debug__:
        raise RuntimeError("Enable assertions")
    p = argparse.ArgumentParser()
    p.add_argument("--mounted", action="store_true")
    p.add_argument("--write", action="store_true")
    args = p.parse_args()
    record = run(args.mounted)
    out = Path(filename).with_suffix(".json")
    if args.write:
        out.write_text(json.dumps(record, indent=2) + "\n")
    verify(record, json.loads(out.read_text()))
    print(out.name, "verified")


def receipt(mounted, start, size):
    route, _ = path(mounted)
    chart, _ = source()
    sites = route[start : start + size]
    assert len(sites) == size
    return dict(
        release="20261203-electric-seams-v1",
        manifest_sha256=chart["manifest_sha256"],
        first=sites[0],
        last=sites[-1],
        size=size,
    )


@cache
def box(n, k):
    occupied = list(combinations(range(n), k))
    index = {m: i for i, m in enumerate(occupied)}
    rows, cols = [], []
    for i, m in enumerate(occupied):
        for j, (a, b) in enumerate(zip(m, m[1:] + (n,), strict=True)):
            if a + 1 < b:
                rows.append(i)
                cols.append(index[m[:j] + (a + 1,) + m[j + 1 :]])
    adj = coo_matrix(
        (np.ones(len(rows)), (rows, cols)), shape=(len(index),) * 2
    ).tocsr()
    adj = adj + adj.T
    k = G * (diags(np.asarray(adj.sum(axis=1)).ravel()) - adj)
    sites = np.asarray(occupied)
    gaps = np.diff(sites, axis=1)
    return sites, gaps, k.tocsr()


def hamiltonian(n, w):
    f = prefix(w)
    assert f[-1] == 0
    sites, gaps, k = box(n, len(w))
    return sites, k + diags((gaps @ (np.array(f[1:-1]) ** 2)) / DEN)


def minimum(h, start=None):
    if start is None:
        start = np.ones(h.shape[0])
    e, u = eigsh(h, k=1, which="SA", tol=1e-13, v0=start)
    z = u[:, 0]
    if z.sum() < 0:
        z = -z
    assert z.min() > -1e-11 and np.linalg.norm(h @ z - e[0] * z) < 1e-10
    return float(e[0]), z


def quartets():
    for i in range(4):
        yield (1,) * i + (5,) + (1,) * (3 - i)
