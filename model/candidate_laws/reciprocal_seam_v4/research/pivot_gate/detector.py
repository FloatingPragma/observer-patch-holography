"""Booked probe after two coherent pivots with a balanced five-stock source."""

import argparse
from collections import defaultdict
from itertools import pairwise
import json

import numpy as np

from ....reciprocal_seam.coupled.electric_audit import operator_state_tables
from ... import cell, delivery
from ..tie_sphere.study import chart, PINS, SEED
from .circuit import Q, Word, circuit, transfer, verify

HELD = (18, 28, 66, 25, 1)
PIVOT = (18, 1, 3)


def validate(g, i):
    tail, f = cell.reference(i)
    assert len(set(HELD)) == 5 and set(HELD) & set(PIVOT) == set(PIVOT[:2])
    assert all(g.has_edge(*e) for path in (HELD, PIVOT) for e in pairwise(path))
    assert not g.has_edge(PIVOT[0], PIVOT[2])
    balance = defaultdict(int)
    for (a, b), x in zip(pairwise(HELD), f, strict=True):
        balance[a] += x
        balance[b] -= x
    assert all(balance[a] == Q[k] for a, k in zip(HELD, (i, *tail), strict=True))
    return Word(i, tail[-1], 0, 0, 0)


def records(g):
    """All label pairs available in the two supplied detector arms."""
    masks = defaultdict(lambda: np.zeros((5, 5)))
    for i in cell.LABELS:
        start = validate(g, i)
        arrived = transfer(start)
        assert arrived == Word(0, start.middle, i, -Q[i], -Q[i])
        # A copied first routing result destroys interference between visits.
        assert len(circuit(start)) == 2
        p = sum(
            abs(a * b) ** 2
            for x, a in circuit(start).items()
            for y, b in circuit(x).items()
            if y == arrived
        )
        assert abs(p - 0.5) < 1e-13
        for k in cell.LABELS:
            if (i <= 3) != (k <= 3):
                continue
            draw = Q[i] - Q[k]
            after = transfer(arrived._replace(right=k))
            assert after == Word(k, start.middle, 0, -draw, -draw)
            initial = start.exterior()
            assert after.exterior() == (initial[0], initial[1], initial[2] - draw)
            masks[after.f, after.g, draw][k - 1, i - 1] = 1
    return masks


def detect(turn, groups, blades):
    """Sum over residual records including all attempts and both weak flips."""
    assert np.max(abs(turn * (1 - sum(groups.values())))) < 1e-13
    plus = 0
    for group in groups.values():
        m = turn * group
        mass = (abs(m) ** 2).sum(axis=(-2, -1)) / 5
        ident = m.trace(axis1=-2, axis2=-1) / 5
        probe = np.einsum("bij,...ji->...b", blades, m) / 5
        plus += mass[..., None] / 2 + (ident.conj()[..., None] * probe).imag
    return plus


def run(mounted=False):
    g, _ = chart(mounted)
    groups = records(g)
    charts, trials = operator_state_tables()
    charts = np.asarray(charts)
    raw = trials @ charts[:, None]
    arms = (raw, charts.conj().transpose(0, 2, 1)[:, None] @ raw)
    blades = np.asarray([np.asarray(b, complex) for _, b in cell.probe_blades()])
    table = delivery.parent()
    received = np.stack([detect(arm, groups, blades) for arm in arms], axis=-1)
    # Control copying the arrival link, which distinguishes three charges.
    copied = {(k, q): v * (cell.Q == q) for k, v in groups.items() for q in set(Q[1:6])}
    c = delivery.CHART
    control = np.stack([detect(arm[c], copied, blades) for arm in arms], axis=-1)
    return dict(
        level=1,
        seed=SEED,
        manifest_sha256=PINS[1][0],
        archive_sha256=PINS[1][1],
        pivot=list(PIVOT),
        reference=list(HELD),
        circuit=verify(),
        table_sha256=delivery.TABLE_HASH,
        chart=c,
        probabilities=received.size,
        sector_sizes={str(k): int(v.sum()) for k, v in groups.items()},
        largest_error=float(np.max(abs(received - table))),
        returned=delivery.strengths(received[c]),
        arrival_link_copied=dict(
            **delivery.strengths(control),
            max_shift=float(np.max(abs(control - table[c]))),
        ),
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--mounted", action="store_true")
    print(json.dumps(run(parser.parse_args().mounted), indent=2))
