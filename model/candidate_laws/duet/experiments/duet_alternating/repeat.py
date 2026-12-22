"""Diagnose and repeat the largest count deviation with the same instrument."""

import gzip
from hashlib import sha256
import json
from pathlib import Path

import numpy as np
from scipy.stats import binom, binomtest

from model.candidate_laws.duet.experiments.duet_paid import meter, release
from model.candidate_laws.duet.experiments.duet_transit import walk
from . import read, run

BASE = Path(__file__).parent


def generate():
    if not __debug__:
        raise RuntimeError("Enable accounting checks")
    row = run.panel(12, 0, 8, 1, run.probes(np.zeros(20)))
    walk.save_bytes(BASE / "repeat.json.gz", release.encoded(row))


def distribution(probability, n):
    # Repeated delays have identical chances. Retain the whole tail in each group.
    parts = []
    for k, m in zip(*np.unique(n, return_counts=True), strict=True):
        parts.append(binom.pmf(np.arange(m + 1), int(m), probability[k]))
    while len(parts) > 1:
        parts.sort(key=len, reverse=True)
        parts.append(np.convolve(parts.pop(), parts.pop()))
    mass = parts[0]
    assert abs(mass.sum() - 1) < 1e-10
    return mass


def report():
    records = json.loads(gzip.decompress((BASE / "receipts.json.gz").read_bytes()))
    raw = gzip.decompress((BASE / "repeat.json.gz").read_bytes())
    cal = read.instrument(records[0][0])
    model = read.design(0, 8, 1)
    p = np.sin(np.arange(run.LIMIT + 1) * model["phase"] / 2) ** 2
    v = release.local_slots(np.zeros(20), 8)
    direct = run.table(v, meter.spatial(1)[:, None] * v, run.LIMIT)[:, 20:].sum(axis=1)
    assert np.max(abs(p - direct)) < 2e-11
    results = []
    for row in (records[1][5], json.loads(raw)):
        assert row[:3] == [0, 8, 1]
        n, addresses, counts, probe, sign, replies = read.parse(row)
        tag = counts < read.M * cal["cut"]
        m = int(tag.sum())
        gain = read.scores(0, addresses, tag, probe)
        bills, waits = read.payments(addresses, probe, replies)
        mass = distribution(p, n)
        conditional = float(p[n].sum())
        assert abs(conditional - np.arange(len(mass)) @ mass) < 1e-7
        tail = min(1.0, 2 * min(mass[: m + 1].sum(), mass[m:].sum()))
        results.append(
            dict(
                charged=m,
                expected=read.N * model["finite"],
                unconditional=float(binomtest(m, read.N, model["finite"]).pvalue),
                given_stops=conditional,
                conditional_tail=float(tail),
                gain=gain,
                errors=int((sign != tag).sum()),
                payments=bills,
                waits=waits,
            )
        )
    return dict(sha256=sha256(raw).hexdigest(), comparisons=results)


def save():
    if not __debug__:
        raise RuntimeError("Enable accounting checks")
    result = report()
    walk.save_result(BASE / "repeat.json", result)
    print(result)


if __name__ == "__main__":
    generate()
    save()
