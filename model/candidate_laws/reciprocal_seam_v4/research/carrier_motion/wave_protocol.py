"""Select an intervention from signed pilots before the new experiments.

Read one field bin at each remote seam, with the age hidden. The two
receivers design one common booking from their matched contact words.
"""

import json
from fractions import Fraction as Q
from itertools import pairwise, product

from .home_clock import LOCAL
from .registration import HERE, digest

SOURCES = [HERE / (x + ".json") for x in ["wave_map", "wave_tests"]]


def pilots(data, t):
    names = data["checks"][t]["names"]
    return [
        {
            k: 0
            if x == "P"
            else round(data["bin_scale"] * Q(data["signals"]["P" + x][t][n - 1]))
            for k, x in zip(LOCAL, names, strict=True)
        }
        for n in [2, 3, 4]
    ]


def readings(standards, perm):
    step = dict(zip(LOCAL, perm, strict=True))
    return {
        i + j + str(n): a[j] - a[i] + b[step[j]] - b[j]
        for n, (b, a) in enumerate(pairwise(standards), 3)
        for i, j in product(LOCAL, repeat=2)
    }


def least(d, keep_age):
    z = sorted((u, k) for k, u in d.items())
    diff = [
        (v - u, i, j) for (u, i), (v, j) in pairwise(z) if keep_age or i[:2] != j[:2]
    ]
    return list(min(diff))


def candidates(edges):
    seen = {LOCAL}
    front = {LOCAL: []}
    for n in range(7):
        yield n, front
        after = {}
        for perm, ops in front.items():
            for e in edges:
                target = perm.translate(str.maketrans(e, e[::-1]))
                if target not in seen:
                    after[target] = ops + [e]
                    seen.add(target)
        front = after


def make():
    sheet, data = [json.loads(f.read_bytes()) for f in SOURCES]
    assert data["prediction"] == digest(SOURCES[0])
    labels = sheet["agreement"]["match"]
    relabel = str.maketrans(LOCAL, labels)

    def in_b(s):
        return "".join(s[labels.index(i)].translate(relabel) for i in LOCAL)

    edges = sorted(sheet["receivers"]["A"]["clocks"])
    standards = {t: pilots(data, t) for t in "AB"}
    winners = {}
    failures = []
    for size, front in candidates(edges):
        for p, seq in front.items():
            fixed = sum(i == j for i, j in zip(p, LOCAL, strict=True))
            if fixed > 1 or (fixed and size != 4):
                continue
            if not fixed and size < 5:
                raise AssertionError
            q = in_b(p)
            books = {"A": readings(standards["A"], p), "B": readings(standards["B"], q)}
            gaps = {t: least(d, not fixed) for t, d in books.items()}
            gap = min(r[0] for r in gaps.values())
            if size == 5:
                assert gap == 0
                failures.append({"order": seq, "collision": gaps["B"]})
            if gap <= 6:
                continue
            if str(size) not in winners or winners[str(size)]["gap"] < gap:
                winners[str(size)] = {
                    "order": seq,
                    "B_order": [e.translate(relabel) for e in seq],
                    "permutation": {"A": p, "B": q},
                    "gap": gap,
                    "nearest": gaps,
                    "tables": books,
                }
    assert len(failures) == 2 and set(winners) == {"4", "6"}
    return {
        "manifest_sha256": sheet["manifest_sha256"],
        "sources": {p.name: digest(p) for p in SOURCES},
        "pilots": standards,
        "five": failures,
        "plans": winners,
    }


if __name__ == "__main__":
    print(json.dumps(make(), separators=(",", ":")))
