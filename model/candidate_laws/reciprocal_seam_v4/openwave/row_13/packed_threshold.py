"""Prices of the widest central split on the four determinant placements."""

from itertools import combinations
import json
from pathlib import Path

from flint import acb, acb_mat, arb, ctx
import numpy as np

from . import packed_phase as native
from . import verify_packed_phase as proof

OUT = Path(__file__).with_suffix(".json")
UNIT = 10**12
STOP = 31
COUNTS = [4, 8, 2, 4]


def rounded(z):
    v = complex(z)
    assert abs(z - acb(v.real, v.imag)) < arb("3e-16") and abs(z) < 1.01
    return v


def colour():
    metric, swaps = proof.colour()
    eye = acb_mat(np.eye(5, dtype=int).tolist())
    for n in range(1, 6):
        a = acb_mat([row[:n] for row in (metric - eye / 8).tolist()[:n]])
        assert a.det().real > 0
    turns = [((eye + s) - acb(0, 1) * (eye - s)) / 2 for s in swaps]
    return np.array([rounded(z) for z in metric.tolist()[0]]), [
        np.array([[rounded(z) for z in row] for row in t.tolist()])
        for t in [*turns, (eye + swaps[2]) / 2]
    ]


def mate(raw, k):
    w, stride, codes, cuts = raw
    m = codes.searchsorted(
        codes + (w[:, k + 1] - w[:, k]) * (stride[k] - stride[k + 1])
    )
    np.testing.assert_array_equal(m[m], np.arange(len(m)))
    return m, (cuts[m, k] ** 2 - cuts[:, k] ** 2)


def prices(raw, starts, even):
    """Occupied A prices by placement, plus the unnormalised lowest branch of B1."""
    w, _, _, field = raw
    g = arb.pi() * 27
    lines = []
    branch = np.zeros((len(w), 5), complex)
    branch[starts[1]] = even[:, 0]
    for j, i in enumerate(starts):
        costs = [arb(int(field[i] @ field[i]))]
        for k in (0, 4, 8):
            x, y = w[i, k : k + 2]
            if x == y:
                if x != 1:
                    continue
                if np.sum(w[i, :k] == 1) == 2:
                    assert j == 1 and k == 4
                    costs += [c + 2 * g for c in costs]
                else:
                    costs = [c + 2 * g for c in costs]
                continue
            other, delta = mate(raw, k)
            b = arb(int(delta[i])) / 2
            s = (b * b + g * g).sqrt()
            costs = [c + g + b + t * s for c in costs for t in (-1, 1)]
            if j == 1:
                assert k in (0, 8)
                branch = (
                    rounded((1 + b / s) / 2) * branch
                    + rounded(g / (2 * s)) * branch[other]
                )
        lines.append(sorted(costs))
    assert list(map(len, lines)) == COUNTS
    assert all(p > lines[1][0] for j, row in enumerate(lines) if j != 1 for p in row)
    assert all(abs(a - b) > arb(".002") for a, b in combinations(sum(lines, []), 2))
    return [[proof.centre(c) for c in row] for row in lines], branch


def gate(raw, k, turns):
    w, _, _, field = raw
    m, delta = mate(raw, k)
    i = np.flatnonzero(w[:, k] != w[:, k + 1])
    j = m[i]
    table = {}
    for e, f in set(zip(field[i, k], field[j, k], strict=True)):
        a, b = proof.coefficients(int(e), int(f))
        phase = acb(0, arb(int(e * e)) / 108).exp()
        table[int(f * f - e * e)] = rounded(a * phase), rounded(b * phase)
    coeff = np.array([table[t] for t in delta[i]])
    stay = coeff[:, 0, None, None]
    move = np.array([table[t][1] for t in delta[j]])[:, None, None]
    rank = (w[:, :k] == 1).sum(1)
    cc = (w[:, k] == 1) & (w[:, k + 1] == 1)
    groups = [(np.flatnonzero(cc & (rank == r)), t) for r, t in enumerate(turns)]

    def step(x):
        x[i] = stay * x[i] + move * x[j]
        for rows, turn in groups:
            if len(rows):
                x[rows] = turn @ x[rows]

    return step


def probes(y):
    a = np.eye(4)
    tests = list(a)
    for i, j in combinations(range(4), 2):
        tests.extend((a[i] + z * a[j]) / np.sqrt(2) for z in (1, 1j))
    return np.rint(UNIT * (abs(y @ np.array(tests).T) ** 2).sum(0)).astype(int).tolist()


def sample(side, layers):
    raw, _, launch = native.prepare(side)
    w, _, _, cuts = raw
    starts = np.argmax((abs(launch[:, :, :4]) ** 2).sum(1), axis=0)
    del launch
    dual, turns = colour()
    lines, one = prices(raw, starts, turns.pop())
    x = np.zeros((len(w), 5, 5), complex)
    x[starts, 0, np.arange(4)] = 1
    x[:, :, 4] = one
    cost = (cuts**2).sum(1)
    gap = (w[:, 5] == 0) & (w[:, 6] == 0) & ((w[:, :5] == 1).sum(1) == 3)
    mask = gap & ((w[:, 4] == 0) | (w[:, 7] == 0))
    screened = mask & (cuts[:, 5] == 0)
    masks = dict(
        floor=screened & (cost == cost.min()),
        screened=screened,
        exposed=mask & ~screened,
    )
    phases = [rounded(acb(0, -arb(i) / 108).exp()) for i in range(int(cost.max()) + 1)]
    phase = np.array(phases)[cost, None, None]
    steps = [gate(raw, k, turns) for k in range(11)]
    for t in range(STOP):
        x *= phase
        for k in layers[t % 4]:
            steps[k](x)
    result = {}
    for name, keep in masks.items():
        y = dual @ x[keep]
        result[name] = dict(
            layouts=int(keep.sum()),
            minimum=int(cost[keep].min()),
            maximum=int(cost[keep].max()),
            free=probes(y[:, :4]),
            low=int(round(UNIT * np.linalg.norm(y[:, 4]) ** 2)),
        )
    short = gap & ~mask
    cutoff = lines[1][0] // proof.UNIT
    opposite = [
        short & (cuts[:, 5] == 0) & (cost > cutoff),
        short & (cuts[:, 5] != 0) & (cost <= cutoff),
    ]
    reversal = [
        int(round(UNIT * np.linalg.norm(x[rows, :, 4] @ dual) ** 2))
        for rows in opposite
    ]
    return dict(prices=lines, observations=result, two_gap_low_reversals=reversal)


def receipt():
    spec = proof.inputs()
    with ctx.workprec(160):
        return dict(
            guide=spec["guide"],
            stop=STOP,
            price_scale=proof.UNIT,
            rate_scale=UNIT,
            **{side: sample(side, spec["guide"]["layers"]) for side in "NP"},
        )


if __name__ == "__main__":
    print(json.dumps(receipt(), indent=2))
