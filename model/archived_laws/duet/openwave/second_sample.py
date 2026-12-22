"""Conditional draws for the four-address comparison. Keep every failed attempt."""

import gzip
import json
from math import log, sqrt

import numpy as np

from .. import candidate as law
from ..receipts import same
from ..quantum.instrument import event
from . import second_phase as phase

ARCHIVE = phase.RECEIPT.with_name("second_sample.json.gz")
RECEIPT = phase.RECEIPT.with_name("second_sample.json")
N = 4096
MODES = ("same", "opposite", "independent")
SEED = 20261221401


def draw(graph, mode, e, rng):
    sim = phase.opening(graph, e, 1, 8)
    z = int(rng.integers(4))
    w = (
        int(rng.integers(4))
        if mode == "independent"
        else z
        if mode == "same"
        else (-z) % 4
    )
    sim.hands[5, 3:] *= 1j * phase.ROOTS[z]
    sim.hands[6, 3:] *= phase.ROOTS[w]
    order = int(rng.integers(2))
    middle = [((0, 6), 1), ((1, 5), 0)]
    if order:
        middle.reverse()
    record = [z, w, order]
    for pair, bit in [((0, 1), 0), *middle, ((0, 1), 0)]:
        rec, answers = sim.compare(event(sim, pair, bit), rng)
        record.append([a["answer"] for a in answers])
        if rec["outcome"] == "waiting":
            break
        assert rec["outcome"] == ("strict" if pair == (0, 1) else "odd")
    return record


def generate():
    graph = law.graph()
    return [
        [draw(graph, mode, e, rng) for _ in range(N)]
        for i in range(6)
        for mode, e, rng in [
            (MODES[i // 2], (-1) ** i, np.random.default_rng(SEED + i))
        ]
    ]


def read(row, mode):
    z, w, order, *steps = row
    assert order in (0, 1) and 0 <= z < 4 and 0 <= w < 4 and 1 <= len(steps) <= 4
    if mode != "independent":
        assert w == (z if mode == "same" else -z % 4)
    for n, a in enumerate(steps):
        assert all(reply in ("ready", "wait") for reply in a[:2])
        if "wait" in a[:2]:
            assert len(a) == 2 and len(steps) == n + 1
            return None
        k = 2 if n in (0, 3) else 1
        assert len(a) == 2 + 2 * k and all(i in law.LEVELS for i in a[2 : 2 + k])
        assert all(0 <= i < 5 for i in a[2 + k :])
    assert len(steps) == 4
    return tuple(int(phase.X[x]) for x in steps[-1][-2:])


def collect(archive):
    rows = json.loads(phase.RECEIPT.read_text())["rows"]
    sim = phase.opening(law.graph(), 1, 1, 8)
    assert phase.touch(sim, {0, 1, 5}) == phase.touch(sim, {0, 1, 6})
    assert len(archive) == 6
    result = []
    for i, records in enumerate(archive):
        mode, e = MODES[i // 2], (-1) ** i
        ref = next(
            a
            for a in rows
            if a["price"] == 4
            and a["probe"] == 1
            and a["bit"] == 0
            and a["source"] == e
        )
        predicted = 0.0 if mode == "independent" else ref[mode][1]
        p = ref["match"] / phase.lottery(sim)
        assert len(records) == N
        hits = [s for r in records if (s := read(r, mode)) is not None]
        n = len(hits)
        xs = [x * y for x, y in hits]
        bins = [xs.count(j) for j in (-1, 0, 1)]
        # Hoeffding plus union bound across five scores on each of six arms.
        radius = sqrt(2 * log(6000) / N)
        conditional = sqrt(2 * log(6000) / n)
        assert abs(n / N - p) < radius / 2
        assert abs(sum(xs) / N - p * predicted) < radius
        assert abs(sum(xs) / n - predicted) < conditional
        single = np.mean(hits, axis=0)
        assert max(abs(single)) < conditional
        result.append(
            dict(
                seed=SEED + i,
                mode=mode,
                field=e,
                trials=N,
                accepted=n,
                minus_zero_plus=bins,
                local=single.tolist(),
                predicted=predicted,
                product=sum(xs) / n,
                all=sum(xs) / N,
                conditional_radius=conditional,
                all_radius=radius,
            )
        )
    return result


def verify(replay=False):
    if not __debug__:
        raise RuntimeError("Use assertions")
    records = json.loads(gzip.decompress(ARCHIVE.read_bytes()))
    if replay:
        assert records == generate()
    data = collect(records)
    if not same(data, json.loads(RECEIPT.read_text())):
        raise ValueError("Paired readings changed")
    return data


if __name__ == "__main__":
    import sys

    print(json.dumps(verify("--replay" in sys.argv), indent=2))
