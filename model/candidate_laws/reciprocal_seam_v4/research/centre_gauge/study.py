"""Whole-code detector after a centre-funded delivery and booked return."""

from collections import defaultdict
from dataclasses import replace
from itertools import pairwise
import json

import numpy as np

from ....reciprocal_seam.coupled.electric_audit import operator_state_tables
from ... import cell, delivery
from ..centre.rule import Contact, full, price, Q, Y, share
from ..tie_sphere.study import chart, PINS, SEED

HELD = (3, 0, 4, 7, 5)
ROUTE = (3, 1, 18)
RIM = (1, 18, 28, 66, 25, 1)
LABELS = cell.LABELS


def reference(i):
    tail, f = cell.reference(i)
    z = tuple(sum(Y[k] for k in (i, *tail)[:j]) % 6 for j in range(1, 5))
    return tuple(zip(f, z, strict=True))


def validate_source(g, i, preload):
    """Balance the held reference and the independent circulation."""
    tail, _ = cell.reference(i)
    amounts = {j: [0, 0] for j in g}
    links = {
        **dict(zip(pairwise(HELD), reference(i), strict=True)),
        (3, 1): (0, 0),
        **{e: (0, preload) for e in pairwise(RIM)},
    }
    for (a, b), (f, z) in links.items():
        assert g.has_edge(a, b)
        for x, s in [(a, 1), (b, -1)]:
            amounts[x][0] += s * f
            amounts[x][1] += s * z
    labels = dict(zip(HELD, (i, *tail), strict=True))
    for a, (f, z) in amounts.items():
        stock = labels.get(a, 0)
        assert f == Q[stock] and z % 6 == Y[stock] % 6


def two_visits(c):
    """The square of the coherent tie on its complete funded orbit."""
    b = full(c)
    assert c.check() == b.check() and full(b) == c
    if c == b:
        return c
    t = np.array([[1 - 1j, 1 + 1j], [1 + 1j, 1 - 1j]]) / 2
    assert np.array_equal(t @ t, [[0, 1], [1, 0]])
    return b


def flight(i, preload):
    """preload=None uses one link. A sector number chooses two."""
    credit = 1
    log = []
    for z in [0] if preload is None else [0, preload]:
        dest = two_visits(Contact(i, 0, 0, 9, z, credit))
        if dest.right != i:
            break
        credit = dest.credit
        log.append(dest)
    return log


def residual(i, k, log):
    """Only the single's current credit is carried between contacts."""
    assert Y[i] == Y[k]
    credit = log[-1].credit
    links = []
    for rec in reversed(log):
        src = replace(rec, right=k, credit=credit)
        dst = full(src)
        assert dst.left == k and full(dst) == src and src.check() == dst.check()
        links.append((dst.f, dst.reserve, dst.z))
        credit = dst.credit
    return tuple(reversed(links)), credit, Q[i] - Q[k]


def masks(preload, copy=False):
    groups = defaultdict(lambda: np.zeros((5, 5)))
    for i in LABELS:
        log = flight(i, preload)
        assert len(log) == (1 if preload is None else 2)
        for k in LABELS:
            if Y[i] != Y[k]:
                continue
            key = residual(i, k, log)
            mark = log[0].z if copy else None
            groups[key, mark][k - 1, i - 1] = 1
    return list(groups.values())


def read(turns, groups, blades):
    """Sum the joint sign probabilities over all unread final record sectors."""
    assert np.max(abs(turns * (1 - sum(groups)))) < 1e-13
    out = 0
    for group in groups:
        x = turns * group
        mass = (abs(x) ** 2).sum(axis=(-2, -1)) / 5
        identity = x.trace(axis1=-2, axis2=-1) / 5
        probe = np.einsum("bij,...ji->...b", blades, x) / 5
        out += mass[..., None] / 2 + (identity.conj()[..., None] * probe).imag
    return out


def relay():
    """Two singly occupied ends. Gates on the relative credit, no stock swap."""
    same = np.diag([int(share(i, j, 1, 0) == (0, 1)) for i in LABELS for j in LABELS])
    for h in map(np.asarray, cell.port_service()):
        for a in (np.kron(h, np.eye(5)), np.kron(np.eye(5), h)):
            assert np.max(abs(same @ a - a @ same)) < 1e-13
    available = []
    for n in range(5):
        row = []
        for i in LABELS:
            j = cell.reference(i)[0][0]
            swapped = share(i, j, 1, 0) == (0, 1)
            s = np.eye(2)[::-1] if swapped else np.eye(2)
            t = (np.eye(2) + 1j * s) / (1 + 1j)
            before = np.linalg.matrix_power(t, n)[:, 0]
            moved = 0
            for amplitude, credit in zip(before, (1, 0), strict=True):
                dest = two_visits(Contact(i, 0, 0, 9, 0, credit))
                if dest.right == i:
                    moved += abs(amplitude) ** 2
            row.append(round(float(moved), 12))
        available.append(row)
    return available


def run(mounted=False):
    g, _ = chart(mounted)
    for z in range(6):
        for i in LABELS:
            validate_source(g, i, z)
    charts, trials = operator_state_tables()
    charts = np.asarray(charts)
    raw = trials @ charts[:, None]
    turns = (raw, charts.conj().transpose(0, 2, 1)[:, None] @ raw)
    blades = np.asarray([np.asarray(b, complex) for _, b in cell.probe_blades()])
    calibration = delivery.parent()
    c = delivery.CHART
    out = {}
    for name, copy in (("retained", False), ("copied_z", True)):
        groups = masks(None, copy)
        for z in (1, 5):
            assert np.array_equal(groups, masks(z, copy))
        p = np.stack([read(t, groups, blades) for t in turns], axis=-1)
        record = np.array([flight(i, None)[0].z for i in LABELS])
        bell = float(np.mean(record[:, None] == record[None, :])) if copy else 1.0
        out[name] = dict(
            bell=bell,
            sector_sizes=[int(m.sum()) for m in groups],
            probabilities=p.size,
            largest_error=float(np.max(abs(p - calibration))),
            chart_shift=float(np.max(abs(p[c] - calibration[c]))),
            **delivery.strengths(p[c]),
        )
    return dict(
        level=1,
        seed=SEED,
        manifest_sha256=PINS[1][0],
        archive_sha256=PINS[1][1],
        held=list(HELD),
        path=list(ROUTE),
        loop=list(RIM),
        prior_held_visit_arrivals=relay(),
        centre_held=[sum(price(z) for _, z in reference(i)) for i in LABELS],
        two_links={
            str(z): [i for i in LABELS if len(flight(i, z)) == 2] for z in range(6)
        },
        calibration_sha256=delivery.TABLE_HASH,
        chart=c,
        results=out,
    )


if __name__ == "__main__":
    import argparse

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--mounted", action="store_true")
    print(json.dumps(run(parser.parse_args().mounted), indent=2))
