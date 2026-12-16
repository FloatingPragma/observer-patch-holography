"""Single-upper gap on the actual seven-visit release and its sign detector."""

from itertools import combinations, product
import json
from math import comb, sqrt
from pathlib import Path

import numpy as np
from scipy.linalg import expm

from ...dynamics import CHARGE_THIRDS, Sector
from . import free_pair_gap as pair, neutral_decoder as decoder

OUT = Path(__file__).with_suffix(".json")


def sources(side):
    """Reduced two-seat inputs at B2. Collapse the original uniform U orders."""
    inp = pair.N_PHASE if side == "N" else pair.P_PHASE
    data, v = pair.lines(side, json.loads(inp.read_bytes()))
    g, _ = pair.t.f.panel(side)
    m = 1 + int(side == "P")
    for links in pair.t.f.LAYERS[:2]:
        v = (g.layer(links) @ v.reshape(-1, 2)).reshape(-1, 5, 2)
    w = data[0].copy()
    w[w == 4] = 0
    w, ids = np.unique(w, axis=0, return_index=True)
    v = v[ids] * sqrt(m + 1)
    np.testing.assert_allclose(pair.t.gram(v), np.eye(2), atol=1e-11, rtol=0)
    for i, j in sorted({tuple(sorted(row[:2])) for row in w}):
        mask = (w[:, 0] == i) & (w[:, 1] == j)
        x = v[mask]
        if i == j == 1:
            for parity in (-1, 1):
                block = (x + parity * g.signs[0] @ x) / 2
                yield [(1, 2), (2, 1)], np.array([block, parity * block]) / sqrt(2)
        elif i == j:
            yield [(i, j)], np.array([x])
        else:
            rev = (w[:, 0] == j) & (w[:, 1] == i)
            assert np.array_equal(w[mask, 2:], w[rev, 2:])
            yield [(i, j), (j, i)], np.array([x, v[rev]])


def local(m, orders, h, u):
    """Three initially exposed outer slots 443..445 and the core pair 446,447."""
    pivot = orders[0]
    init = [0, 0, 0, *pivot]
    for _ in range(u):
        init[init.index(0)] = 4
    cut = np.cumsum([CHARGE_THIRDS[lbl] for lbl in init]) - 3 * (m - 1)
    sector = Sector([(i, i + 1) for i in range(4)], dict(enumerate(init)), cut[:-1])
    v = np.zeros((len(sector.words), len(orders), 2), complex)
    # amplitudes for direct and for normalized projection onto ker B
    p = float(decoder.F(decoder.launch(m)["low_pair_leakage"]))
    coef = np.array([1, -2 / 446, 6 / (446 * 445)]) * sqrt(1 - p)
    for k, order in enumerate(orders):
        word = [0, 0, 0, *order]
        for occ in combinations([i for i, c in enumerate(word) if c == 0], u):
            j = h + sum(i < 3 for i in occ)
            z = tuple(4 if i in occ else c for i, c in enumerate(word))
            v[sector.words.index(z), k] = np.array([float(j == 0), coef[j]]) / sqrt(
                m + 1
            )
    words = np.array(sector.words)
    gap = ((words[:, :2] == 4).sum(1) + h == 1) & ((words[:, :3] != 0).sum(1) + h == 1)
    ans = {}
    for t in range(3, 17):
        active = {3: [2], 4: [3], 8: [0], 9: [1], 10: [2], 15: [0], 16: [1]}.get(t, [])
        v = np.einsum("ij,jka->ika", expm(-1j * sector._generator(active)), v)
        if t in (9, 16):
            ans[t] = v[gap].copy()
        if t == 9:
            v = np.concatenate(
                [v, v[:, :, :1] * np.where(gap, -1, 1)[:, None, None]], axis=2
            )
    return [*ans[9].transpose(2, 0, 1), *ans[16].transpose(2, 0, 1)]


def readings(side):
    m = 1 + int(side == "P")
    keys = ("direct9", "sign9", "direct16", "sign16", "flip16")
    forms = {k: np.zeros((2, 2), complex) for k in keys}
    for orders, block in sources(side):
        tail = m + 1 - orders[0].count(0)
        block = block.reshape(len(orders), -1, 2)
        for h, b in product(range(2), range(tail + 1)):
            if h + b > m:
                continue
            # h U among 443 untouched seats, b among omitted core neutrals
            for key, amp in zip(keys, local(m, orders, h, m - h - b), strict=True):
                response = np.einsum("ab,bci->aci", amp, block)
                forms[key] += comb(443, h) * comb(tail, b) * pair.t.gram(response)
    return {k: pair.t.facts(f) for k, f in forms.items()}


def horizons(slots):
    pos, n = 446, 0
    result = {}
    while pos:
        n += 1
        if slots[pos - 1] == (n - 1) % 7:
            if pos in (225, 224, 2, 1):
                result[str(pos)] = n - 1
            pos -= 1
    return result


def read():
    holders, slots, manifest = decoder.chart()
    assert list(slots[443:448]) == [0, 1, 2, 3, 1]
    return dict(
        manifest=manifest,
        holders_443_to_447=list(map(int, holders[443:448])),
        last_with_empty_prefix=horizons(slots),
        unit=pair.UNIT,
        N=readings("N"),
        P=readings("P"),
    )


if __name__ == "__main__":
    OUT.write_text(json.dumps(read(), indent=2) + "\n")
