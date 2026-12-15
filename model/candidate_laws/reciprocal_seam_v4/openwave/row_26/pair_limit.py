"""One closed group, two sweeps. Exact colliding mixtures for each pair of reporters."""

from itertools import combinations
import json
from pathlib import Path

from flint import acb, arb, arb_mat, ctx
import numpy as np

from . import second_volume as s

OUT = Path(__file__).with_suffix(".json")
GROUP = 4076866754
# Rows in the three possible vacancy placements. Normalize separately.
PROBES = ((1, -1, 0), (0, 1, -1), (1, 0, -1), (1, -1 + 1j, -1j), (1, 1, 1))


def flight(sector, columns):
    # Integer launch coefficients. Normalize probabilities at the end.
    psi = [[acb(x) for x in row] for row in columns]
    cost = [arb(0) for _ in PROBES]
    g = arb.pi() / 4
    i = acb(0, 1)
    for sweep in range(2):
        for layer in sector.layers:
            if sweep == 0:
                for e in layer:
                    for j, k in enumerate(sector.swaps[e]):
                        for q, x in enumerate(psi[j]):
                            cost[q] += g * abs(x - psi[k][q]) ** 2 / 2
            for e, perm in enumerate(sector.swaps):
                rows = []
                for j, k in enumerate(perm):
                    a = arb(int(sector.fluxes[j][e]) ** 2) / 108
                    if e not in layer or j == k:
                        rows.append([(-i * a).exp() * x for x in psi[j]])
                        continue
                    b = arb(int(sector.fluxes[k][e]) ** 2) / 108
                    d = (b - a) / 2
                    h = (g * g + d * d).sqrt()
                    t = h.sin() / h
                    phase = (-i * (a + d + g)).exp()
                    stay = phase * (h.cos() + i * d * t)
                    go = phase * i * g * t
                    rows.append(
                        [stay * x + go * y for x, y in zip(psi[j], psi[k], strict=True)]
                    )
                psi = rows
    norm = (2, 2, 2, 4, 3)
    return (
        [v / n for v, n in zip(cost, norm, strict=True)],
        [[abs(x) ** 2 / n for x, n in zip(row, norm, strict=True)] for row in psi],
    )


def difference(cost, rows):
    # The first three probabilities suffice by normalization. The last probe
    # is the common baseline. Unnormalized positive and negative parts cancel.
    a = [[p - row[-1] for p in row[:-1]] for row in rows[:3]]
    c = [(-1) ** j * arb_mat([r[:j] + r[j + 1 :] for r in a]).det() for j in range(4)]
    c.append(-sum(c))
    gap = abs(sum(x * v for x, v in zip(c, cost, strict=True)))
    assert gap > 0
    half = sum(map(abs, c)) / 2
    assert gap > arb("0.06719") * half
    return [float(x / half) for x in c], gap / half


def report():
    key, homes = s.v.find(GROUP)
    _, sector, _, lower, basis = s.apparatus(key, -1)
    out = {}
    with ctx.workprec(128):
        price, table = flight(sector, (basis[:, 1:] @ np.asarray(PROBES).T).tolist())
        for a, b in combinations(range(6), 2):
            probs = [[arb(0) for _ in PROBES] for _ in range(4)]
            for j, row in enumerate(table):
                code = int(lower[j, a] + 2 * lower[j, b])
                for q, p in enumerate(row):
                    probs[code][q] += p
            weights, gap = difference(price, probs)
            out[f"{a}{b}"] = dict(
                contrast=[round(x, 13) for x in weights], gap=round(float(gap), 12)
            )
    return dict(
        group=GROUP,
        field=-1,
        homes=homes.tolist(),
        letters=key[1],
        order=key[2],
        orders_sha256=s.o.PIN,
        manifest_sha256=s.o.ci.g.PIN,
        comparisons=out,
    )


if __name__ == "__main__":
    OUT.write_text(json.dumps(report(), indent=2) + "\n")
