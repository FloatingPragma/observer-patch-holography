"""Predict the first exchange without its meters and check its field increment."""

import argparse
from collections import Counter
import json
from pathlib import Path
from statistics import NormalDist

import numpy as np
from scipy.special import log_ndtr

from ....chime import ports, sphere
from ....unison_loom import archive_math, balance, connection, reader
from ..read import count
from ..run import check_kernel
from ..work_read import source
from .report import measure
from .rule import FOLLOWUP, inventory


def log_move(field):
    """Average over the unseen opening mean and contrast in the work comparison."""
    return np.logaddexp(
        log_ndtr((-field - 1) / np.sqrt(3)),
        log_ndtr(field / np.sqrt(3)) - (field + 0.5) / 3,
    ) - np.log(2)


def log_score(moved, field):
    log = log_move(field)
    return np.where(moved, log, np.log1p(-np.exp(log)))


def previous(info, initial, flow):
    """Write zero first. Update using only the preceding complete reports."""
    m = reader.layout(info)
    graph = connection.Mesh(info)
    np.testing.assert_array_equal(m.pair, graph.ends)
    link = connection.turns(m.port, initial)
    other = reader.pulses(ports.H[m.port], np.sqrt(reader.S) * initial / 2)
    field, check = np.zeros_like(link), np.zeros_like(other)
    one = np.zeros_like(flow, dtype=float)
    two = np.zeros_like(one)
    for t, prior in enumerate(flow[:-1], 1):
        link, field = graph.step(link, field, prior)
        one[t] = connection.central(field)
        _, gradient = reader.loops_and_gradient(m, other)
        check += prior[:, None, None] * reader.Y - reader.H * gradient
        other = other @ reader.drift(check)
        two[t] = check[:, :3, :3].trace(axis1=1, axis2=2).imag
    return one, two


def panel(info, tape, signs):
    count(info)
    raw, first, unused = inventory(info, sphere._codes(info))
    code = raw[:52]
    flow = code // 3 % 3 - code // 27
    n = len(code)
    if not n:
        return dict(unused=unused, steps=0, comparison=0)
    first = first[:n]
    before, other = previous(info, tape["lo"][0] - tape["hi"][0], flow)
    error = float(abs(before - other)[first].max(initial=0))
    if not error <= 1e-6:
        raise ArithmeticError("Disagreement on the incoming field")
    bare = np.cumsum(flow, axis=0) - flow
    a, b = code // 27, code // 9 % 3
    # A separate set of reports tests the unit contribution to the field.
    _, _, transfer, _, _, _, _, close, z, B = balance.observations(info, tape, signs)
    np.testing.assert_array_equal(transfer[:n], flow)
    out = dict(steps=n, unused=unused, comparison=error)
    for tag, total in (("vacancy", 1), ("double", 3)):
        take = first & (a + b == total)
        g = flow.astype(float) * take
        moved = g[take] != 0
        direction = (b - a)[take]
        field = direction * before[take]
        actual = log_score(moved, field)
        rivals = dict(zero=0, transfers=direction * bare[take], reversed=-field)
        out[tag] = dict(
            first=len(field),
            moves=int(moved.sum()),
            expected=float(np.exp(log_move(field)).sum()),
            **{
                k: float((actual - log_score(moved, r)).sum())
                for k, r in rivals.items()
            },
            **source(g, close[:n], z[:n] @ B.T, B)
        )
    return out


def report(root, collider):
    check_kernel(collider)
    with archive_math.arithmetic(collider / "docs/kernel"):
        results = measure(root, FOLLOWUP, analysis=panel)
    summary = {}
    total = Counter()
    for tag in ("vacancy", "double"):
        row = Counter()
        for case in results["bookings"].values():
            if case["steps"]:
                row.update(case[tag])
        if not row["moves"]:
            raise ValueError("No current to measure")
        total.update(row)
        center = row["signal"] / row["moves"]
        radius = (
            NormalDist().inv_cdf(1 - 0.01 / 4) * np.sqrt(row["noise"]) / row["moves"]
        )
        summary[tag] = dict(
            **row, gain=[center, float(center - radius), float(center + radius)]
        )
    return dict(
        **results,
        groups=summary,
        comparison=max(r["comparison"] for r in results["bookings"].values()),
        log_ratios={k: total[k] for k in ("zero", "transfers", "reversed")}
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for key in ("root", "collider", "output"):
        parser.add_argument(key, type=Path)
    args = parser.parse_args()
    args.output.write_text(
        json.dumps(report(args.root, args.collider), indent=2, allow_nan=False) + "\n",
        encoding="utf-8",
    )
