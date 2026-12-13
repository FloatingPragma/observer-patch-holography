"""A four-holder charged sweep read by detectors on three adjacent sites."""

from itertools import combinations
import json

import numpy as np
from scipy.linalg import expm

from ... import source
from ...dynamics import RATE, Sector
from ...research.free_records.box import cli


IDS = (24, 2, 5, 21)
EDGES = ((2, 5), (5, 21), (24, 2))
PAIRS = list(combinations(range(4), 2))
ALLOWED = [
    (i, j)
    for i, j in combinations(range(6), 2)
    if not {0, 3} <= (set(PAIRS[i]) ^ set(PAIRS[j]))
]


def wiring(mounted):
    info = source.check_chart(mounted)
    runs = json.loads((source.RUNS / "manifest.json").read_text())
    row = next(q for q in runs["runs"] if q["level"] == 1 and q["seed"] == info["seed"])
    with np.load(source.RUNS / row["archive"]) as a:
        raw = a["primary_rows"]
        ports, _ = source.native_inputs(a["neighbors"], a["reverse"], raw)
    ranks = np.ascontiguousarray(raw[:, 8:14]).view("<u2")
    links = {(i, j): int(ranks[i, s]) for i, t in enumerate(ports) for s, j in t}
    assert [links[i, j] for i, j in EDGES] == [10, 11, 23]
    for i, j in (*EDGES, (24, 27), (5, 7), (21, 23), (23, 20)):
        assert links[i, j] == links[j, i] > 0
    return info


def sector(neutral):
    labels = [4, 4, 0, 0] if neutral else [5, 5, 1, 1]
    s = Sector(
        EDGES,
        dict(zip(IDS, labels, strict=True)),
        (0, 0, 0) if neutral else (-5, -3, -2),
    )
    assert s.layers == ((0,), (1, 2))
    assert s.exterior == ((0, 0, 0, 0) if neutral else (0, -1, -2, -1))
    order = [
        next(
            i
            for i, w in enumerate(s.words)
            if tuple(j for j, h in enumerate(IDS) if w[s.owners.index(h)] == labels[0])
            == pair
        )
        for pair in PAIRS
    ]
    return s, order


def project(u, target):
    unit = np.eye(6)
    basis = [np.outer(e, e) for e in unit]
    for i, j in ALLOWED:
        a = np.outer(unit[i], unit[j])
        basis.extend([(a + a.T) / np.sqrt(2), 1j * (a - a.T) / np.sqrt(2)])
    changes = np.array([u.conj().T @ a @ u - a for a in basis]).reshape(len(basis), -1)
    _, singular, v = np.linalg.svd(
        np.hstack((changes.real, changes.imag)).T, full_matrices=False
    )
    null = v[singular < 1e-11]
    coeff = np.array([np.vdot(a, target).real for a in basis])
    q = np.einsum("a,aij->ij", null.T @ (null @ coeff), basis)
    return q, singular


def meter(v, q):
    p = abs(v) ** 2
    value = p @ q.diagonal().real
    settings = []
    for i, j in ALLOWED:
        a, b = [abs(v[i] - z * v[j]) ** 2 / 2 for z in (1, 1j)]
        settings.extend([float(a), float(b)])
        half = (p[i] + p[j]) / 2
        value += 2 * (q[i, j] * complex(half - a, b - half)).real
    return dict(position=p.tolist(), pairs=settings, value=float(value))


def trial(neutral):
    s, order = sector(neutral)
    ix = np.ix_(order, order)
    f = np.diag(s.electric[order])
    m, right, left = [(np.eye(6) - np.eye(6)[p])[ix] for p in s.swaps]
    outer_signs = left + right
    middle = expm(-1j * (f + RATE * m))
    ends = expm(-1j * (f + RATE * outer_signs))
    u = ends @ middle
    links = np.array(s.fluxes)[order][:, [2, 0, 1]]
    outer = np.diag((links[:, 0] ** 2 + links[:, 2] ** 2) / 108)
    disconnected = 2 * (outer_signs + outer / RATE)
    np.testing.assert_allclose(
        project(ends, disconnected)[0], disconnected, atol=1e-12, rtol=0
    )
    target = m + outer_signs + middle.conj().T @ outer_signs @ middle + 2 * f / RATE
    q, sv = project(u, target)
    residual = float(np.linalg.norm(u.conj().T @ q @ u - q))
    assert residual < 1e-12 and np.linalg.eigvalsh(q)[0] > -1e-12
    if neutral:
        np.testing.assert_allclose(target, q, rtol=0, atol=1e-12)
    runs = []
    for index in (0, 5):
        bank = []
        for n in (0, 1, 4, 12):
            v = s.evolve(2 * n, np.eye(6)[order[index]])[order]
            bank.append(
                dict(sweep=n, **meter(v, q), raw=float(np.vdot(v, target @ v).real))
            )
        runs.append(bank)
    return dict(
        fields=links.tolist(),
        singular=sv.tolist(),
        residual=residual,
        eigenvalues=np.linalg.eigvalsh(q).tolist(),
        real=q.real.tolist(),
        imag=q.imag.tolist(),
        detached=disconnected.real.tolist(),
        runs=runs,
    )


def read(mounted=False):
    info = wiring(mounted)
    return dict(
        release=info["release"],
        manifest_sha256=info["manifest_sha256"],
        holders=list(IDS),
        priorities=[23, 10, 11],
        basis=[list(p) for p in PAIRS],
        settings=[list(p) for p in ALLOWED],
        charged=trial(False),
        neutral=trial(True),
    )


if __name__ == "__main__":
    cli(read, __file__)
