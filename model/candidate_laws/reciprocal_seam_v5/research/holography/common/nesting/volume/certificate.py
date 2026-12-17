"""Outward decrease of normalized deficit at every registered survey depth."""

import json
from itertools import pairwise

from flint import arb, arb_mat, ctx

from . import read


def counts(info, pieces, word, j=-4):
    net, _, _, _, _, signs, _ = info
    size = len(net["sites"])
    m = [[arb(int(a == b)) for b in range(size)] for a in range(size)]
    for k in net["trees"][0]:
        x, y = [net["sites"].index(h) for h in net["order"][k][1:]]
        p = read.survey.probability(j, signs[k] * word[k])
        left, right = m[x], m[y]
        m[x] = [(1 - p) * a + p * b for a, b in zip(left, right, strict=True)]
        m[y] = [p * a + (1 - p) * b for a, b in zip(left, right, strict=True)]
    out = []
    for part in pieces:
        op = arb_mat([[m[x][y] for y in part] for x in part])
        one = arb_mat([[1] for _ in part])
        v = one
        row = []
        for _ in range(read.HORIZON):
            v = op * v
            row.append(len(part) - (one.transpose() * v)[0, 0])
        out.append(row)
    return list(zip(*out, strict=True))


def proof():
    reg, words, rows, digests = read.compare.sharp.replay()
    pairs, _, _ = read.compare.sharp.holding(words, rows)
    info, pieces = read.settings(reg)
    early, late, ratio = [], [], []
    with ctx.workprec(192):
        for i, k, d in pairs:
            first, second = [counts(info, pieces, words[x]) for x in (i, k)]
            for n, (a, b) in enumerate(zip(first, second, strict=True), 1):
                deficit = [z - y for z, y in zip(a, b, strict=True)]
                assert deficit[0] > 0 and deficit[1] > 0
                if n <= 3:
                    loss = deficit[1] - deficit[2]
                    assert loss > 0
                    early.append(float(loss.lower()))
                else:
                    loss = arb(3) / 2 * deficit[2] - deficit[3]
                    assert deficit[2] > 0 and loss > 0
                    late.append(float(loss.lower()))
                    ratio.append(float((deficit[3] / deficit[2]).upper()))
                ref = [
                    (d * x + (d - 1) * y) / (2 * d - 1)
                    for x, y in zip(a, b, strict=True)
                ]
                if n <= 10:
                    assert any(x > y for x, y in pairwise(ref))
                else:
                    assert all(x < y for x, y in pairwise(ref))
                    normalized = [
                        x / z.root(3) ** 2 for x, z in zip(deficit, ref, strict=True)
                    ]
                    assert any(x > y for x, y in pairwise(normalized))
    assert min(early) > 0.001 and min(late) > 0.000009 and max(ratio) < 1.463
    return {
        "manifest": digests["manifest.json"],
        "arms": len(pairs),
        "early": len(early),
        "late": len(late),
        "minimum_early_drop": min(early),
        "minimum_late_gap": min(late),
        "maximum_late_ratio": max(ratio),
    }


if __name__ == "__main__":
    out = proof()
    (read.HERE / "certificate.json").write_text(json.dumps(out, indent=2) + "\n")
    print(out)
