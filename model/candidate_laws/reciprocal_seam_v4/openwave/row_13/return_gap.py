"""One recorded full span and seven later returns of the right triple."""

from itertools import combinations
import json
from pathlib import Path

import numpy as np

from . import gap_witness as g
from .fragment_flight import rotations

OUT = Path(__file__).with_suffix(".json")
FLAG = np.diag([1, 1, -1])
FIRST, LAST = 338, 371


def panel(side, slots, first=FIRST, last=LAST):
    """Even ordered colours. Codes 0,1,2 mean empty, positive and weak."""
    n = last - first + 1
    triples = np.asarray(list(combinations(range(n), 3)))
    pos = np.repeat(triples, 3, axis=0)
    w = np.zeros((len(pos), n), np.int8)
    w[np.arange(len(w))[:, None], pos] = 1
    w[np.arange(len(w)), triples.ravel()] = 2
    weak = -3 if side == "N" else 0
    fields = -2 - weak + np.cumsum(np.array([0, 1, weak])[w], axis=1)
    assert not fields[:, -1].any()
    rungs = np.sum(fields**2, axis=1)
    weights = 3 ** np.arange(n)
    code = w @ weights
    order = np.argsort(code)
    blocks = [[] for _ in range(7)]
    for j in range(n - 1):
        i = np.flatnonzero(w[:, j] < w[:, j + 1])
        dest = code[i] + (w[i, j + 1] - w[i, j]) * (weights[j] - weights[j + 1])
        k = order[np.searchsorted(code[order], dest)]
        assert np.array_equal(code[k], dest)
        values = rotations(rungs[k] - rungs[i])
        blocks[slots[first + j] - 1].append((i, k, *(v[:, None] for v in values)))
    return w, pos + first, rungs, blocks


def sweep(v, data, slots, first=FIRST):
    w, _, rungs, blocks = data
    phase = np.exp(-1j * rungs / 108)[:, None]
    for t, block in enumerate(blocks, 1):
        for j, link in [(0, first - 1), (-1, first + w.shape[1] - 1)]:
            if slots[link] == t:
                assert not v[w[:, j] != 0].any()
        for i, k, a, b, c, d in block:
            x, y = v[i], v[k]
            v[i], v[k] = a * x + b * y, c * x + d * y
        v *= phase


def gram(a):
    return a.conj().T @ a


def forms(side, slots):
    data = panel(side, slots)
    w, pos, rungs, _ = data
    home = np.all(pos == [353, 354, 355], axis=1)
    wide = (pos[:, 0] == 351) & (pos[:, 2] == 357)
    v = np.zeros((len(w), 3), complex)
    v[home] = np.eye(3)
    sweep(v, data, slots)
    tip = gram(v[wide & (w[:, 357 - FIRST] == 2)])
    span = gram(v[wide])
    v = np.column_stack((v * wide[:, None], v * ~wide[:, None]))
    later = []
    for t in range(28, 71, 7):
        sweep(v, data, slots)
        yes, no = v[:, :3], v[:, 3:]
        both = yes + no
        np.testing.assert_allclose(gram(both), np.eye(3), atol=2e-12, rtol=0)
        cross = yes.conj().T @ (rungs[:, None] * no) / 108
        later.append(
            (
                t,
                dict(
                    span_then_home=gram(yes[home]),
                    copy_home=gram(yes[home]) + gram(no[home]),
                    free_home=gram(both[home]),
                    copy_debit=-(cross + cross.conj().T),
                ),
            )
        )
    return span, tip, later


def run(side, slots):
    a = g.tagged(side, slots)

    def pilots(effect):
        def read(matrix):
            b = a.reshape(-1, 2)
            return g.m.d.t.facts(
                b.conj().T @ np.einsum("ij,jkl->ikl", matrix, a).reshape(-1, 2)
            )

        return [read(effect), read(FLAG @ effect @ FLAG)]

    span, tip, later = forms(side, slots)
    return dict(
        span=pilots(span),
        tip=pilots(tip),
        returns=[
            dict(stop=t, **{k: pilots(x) for k, x in entry.items()})
            for t, entry in later
        ],
    )


def report():
    _, slots = g.m.d.launch.n.chart()
    return dict(
        manifest=json.loads(g.OUT.read_bytes())["manifest"],
        phases=["zero", "pi"],
        scale=g.SCALE,
        **{s: run(s, slots) for s in "NP"},
    )


if __name__ == "__main__":
    OUT.write_text(json.dumps(report(), indent=2) + "\n")
