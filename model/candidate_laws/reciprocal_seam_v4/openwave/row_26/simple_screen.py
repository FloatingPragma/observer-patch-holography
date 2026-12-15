"""Three determinants and finite contrasts on the registered nine."""

from fractions import Fraction as Q
from functools import cache
from itertools import combinations, permutations
import json
from math import log
from pathlib import Path

import numpy as np

from . import nested_screen as n

OUT = Path(__file__).with_suffix(".json")
REGIONS = ("GHI", "BFA", "CDE")
PAIRS = tuple("".join(e) for e in combinations(n.LABELS, 2))
LAYERS = ((), ("DG",), ("GH",), ("GI", "BC"), ("CD", "BF"), ("DE", "AB"), ("DG",))
ARMS = ("blank", "turn", "inverse", "det+", "det-", "sym+", "sym-")


@cache
def perm(edge):
    words = n.basis()[1]
    i, j = map(n.LABELS.index, edge)
    swapped = words.copy()
    swapped[:, [i, j]] = words[:, [j, i]]
    weights = 3 ** np.arange(8, -1, -1)
    rows = np.searchsorted(words @ weights, swapped @ weights)
    assert np.array_equal(words[rows], swapped)
    return rows


def launch():
    """Integer real and imaginary amplitudes. Each column normalizes separately."""
    words = n.basis()[1]
    det = np.zeros((3, 3, 3), dtype=np.int64)
    for t, sign in zip(permutations(range(3)), (1, -1, -1, 1, 1, -1), strict=True):
        det[t] = sign
    v = np.ones(len(words), dtype=np.int64)
    for group in ("ADG", "BCH", "EFI"):
        v *= det[tuple(words[:, n.LABELS.index(k)] for k in group)]
    assert v @ v == 216
    s, t, u = (perm(e) for e in ("GH", "HI", "GI"))
    cyclic = v + v[s[t]] + v[t[s]]
    odd = v[s] + v[t] + v[u]
    a, b = cyclic - odd, cyclic + odd  # six times the projected columns
    real = np.stack([v, v, v, 6 * v - a, 6 * v - a, 6 * v - b, 6 * v - b], axis=1)
    imag = np.stack([0 * v, v[s], -v[s], a, -a, b, -b], axis=1)
    return real, imag


def history():
    """Follow the arms on fresh copies. Ignore common phase and norm factors."""
    a, b = launch()
    for layer in LAYERS:
        for edge in layer:
            s = perm(edge)
            a, b = a - b[s], b + a[s]
        norm = np.sum(a * a + b * b, axis=0)

        def expectation(rows):
            raw = np.sum(a * a[rows] + b * b[rows], axis=0)
            return [Q(int(x), int(d)) for x, d in zip(raw, norm, strict=True)]

        pairs = {k: expectation(perm(k)) for k in PAIRS}
        regions = {}
        for name in REGIONS:
            i, j, k = name
            cycle = expectation(perm(i + j)[perm(j + k)])
            swaps = [pairs["".join(sorted(e))] for e in combinations(name, 2)]
            total = [sum(row) for row in zip(*swaps, strict=True)]
            sym = [(1 + s + 2 * c) / 6 for s, c in zip(total, cycle, strict=True)]
            regions[name] = dict(
                cycle=cycle, swap_sum=total, all_same=[3 * q / 10 for q in sym]
            )
        yield pairs, regions


def contrast(row):
    _, plus, minus, a, b, c, d = row
    return plus - minus, (5 * (a - b) + c - d) / 2


def slopes(table, arm):
    s = contrast(table["swap_sum"])[arm]
    c = contrast(table["cycle"])[arm]
    dp, dq, dr = (2 * c - s) / 6, (2 * c + s) / 6, -2 * c / 3
    return dict(
        swap_sum=str(s),
        cycle=str(c),
        sectors=list(map(str, (dp, dq, dr))),
        all_same=str(contrast(table["all_same"])[arm]),
        logical_nats=round(-float(dq) * log(10) - float(dr) * log(8), 12),
    )


def report():
    steps = list(history())
    return dict(
        release=n.reg.RELEASE,
        run=n.reg.RUN,
        manifest_sha256=n.reg.DIGEST,
        holders=dict(zip(n.LABELS, [*n.reg.KEYS, 1549354375, 1549354418], strict=True)),
        layers=LAYERS,
        arm_order=ARMS,
        scope="Prepared singlets and recorded comparisons. No geometry inferred.",
        records_at_five={
            name: {key: list(map(str, row)) for key, row in table.items()}
            for name, table in steps[5][1].items()
        },
        slopes_at_five={
            name: dict(turn=slopes(table, 0), sectors=slopes(table, 1))
            for name, table in steps[5][1].items()
        },
        pair_slopes_nonzero_for_sectors=[
            sum(contrast(row)[1] != 0 for row in pairs.values()) for pairs, _ in steps
        ],
        blank_GH_swap=[str(pairs["GH"][0]) for pairs, _ in steps],
    )


if __name__ == "__main__":
    print(json.dumps(report(), indent=2))
