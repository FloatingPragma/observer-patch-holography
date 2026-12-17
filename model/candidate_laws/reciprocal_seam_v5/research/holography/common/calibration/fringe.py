"""Bound a common continuous date within a finite prior using five local binary readings."""

import json

from flint import acb, arb, ctx

from ..echo import solve
from . import design as d


def cover(phases, weights, windows, end=32):
    # The leaf's first contact adds one rotation. The other gates
    # fix its launch vector after removing the common energy.
    factors = [
        [acb(0, a * k).exp() * w for a, w in zip(phases, weights, strict=True)]
        for k in range(1, len(windows) + 1)
    ]
    uncertain = [(0, end << 21)]
    keep = []
    total = 0
    while uncertain:
        lo, hi = uncertain.pop()
        total += 1
        t = arb(lo + hi) / (1 << 22)
        r = arb(hi - lo) * arb.pi() / (1 << 22)
        z = [acb(0, a * t).exp() for a in phases]
        for row, (left, right) in zip(factors, windows, strict=True):
            amp = abs(sum(a * x for a, x in zip(row, z, strict=True)))
            if amp + r < left or amp - r > right:
                break
        else:
            if hi == lo + 1:
                keep.append(lo)
            else:
                mid = (lo + hi) // 2
                uncertain.extend([(lo, mid), (mid, hi)])
    assert 9 << 21 in keep
    return [min(keep) / (1 << 21), (max(keep) + 1) / (1 << 21), total]


def check():
    train, held = d.open_data()
    reg = train["registration"]
    cases = []
    with ctx.workprec(140):
        for name, bank in train["cohorts"].items():
            fields = solve.solve(reg, bank)["recovered"]
            for h, panel in enumerate(held[name]):
                for run, row in zip(reg["runs"], panel, strict=True):
                    sender, j = run
                    a = reg["sites"].index(sender)
                    U, _, _, _ = d.evolution(reg, h, sender, j, fields)
                    phases, V, *_ = d.weights(U, reg["sites"].index(1119))
                    weights = [abs(V[a, k]) ** 2 for k in d.IX]
                    windows = [
                        [arb(v).sqrt() for v in solve.window(r[a], reg["shots"])]
                        for r in row["later"]
                    ]
                    cases.append([name, h, sender, j, *cover(phases, weights, windows)])
    return cases


if __name__ == "__main__":
    result = check()
    (d.HERE / "fringe.json").write_text(json.dumps(result) + "\n")
    print(min(v[4] for v in result), max(v[5] for v in result))
