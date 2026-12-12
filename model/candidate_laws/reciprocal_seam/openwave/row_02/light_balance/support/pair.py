"""Which two observers rule out false discharges across all five apertures?"""

from fractions import Fraction as Q
from hashlib import sha256
from itertools import combinations
import json
from math import comb, lcm
import sys

import numpy as np
import sympy as sp

from . import discharge as d

OUT = d.HERE / "pairs.json"


def compare(c, reference, second):
    sites = sorted(set(sum(c["faces"], [])))
    edges = [(x, y) for x, y, _ in c["links"]]
    n = len(sites)
    cut = sp.Matrix([[int(x == i) - int(y == i) for x, y in edges] for i in sites[:-1]])
    green = (cut * cut.T).inv()
    scale = lcm(*(int(x.q) for x in green))
    matrix = np.zeros((n, n), dtype=np.int64)
    assert 144 * max(abs(x) for x in green * scale) < 2**63
    matrix[:-1, :-1] = np.array(green * scale, dtype=np.int64)
    allowance = Q(c["chosen"]["blank"])
    ceiling = 36 * scale * allowance
    assert ceiling.denominator == 1
    ids = [sites.index(i) for i in reference]
    targets = np.array(list(reference.values()))
    first, other = sites.index(d.A), sites.index(second)
    occupied = np.array(list(combinations(range(n), 8)))
    possible = []
    sample = None
    best = None
    for indices in combinations(range(8), 2):
        q = np.zeros((len(occupied), n), dtype=np.int64)
        np.put_along_axis(q, occupied, 1, axis=1)
        np.put_along_axis(q, occupied[:, indices], -3, axis=1)
        cost = np.sum((q @ matrix) * q, axis=1)
        possible.append(q[cost <= int(ceiling)][:, ids] == targets)
        matching = np.flatnonzero((q[:, first] == 0) & (q[:, other] == -3))
        if matching.size:
            i = matching[cost[matching].argmin()]
            if best is None or cost[i] < best:
                best = int(cost[i])
                sample = dict(
                    negative=[x for x, v in zip(sites, q[i], strict=True) if v == -3],
                    positive=[x for x, v in zip(sites, q[i], strict=True) if v == 1],
                )
    answers = np.vstack(possible)
    match = answers.astype(np.int64)
    counts = match.T @ match
    low = Q(best, 36 * scale)

    def passing(which):
        return int(
            answers[:, [list(reference).index(v) for v in which]].all(axis=1).sum()
        )

    row = dict(
        extra=c["faces"][3:],
        placements=len(occupied) * comb(8, 2),
        within_budget=len(match),
        source=passing([d.A]),
        partner=passing([d.A, d.H]),
        second_only=passing([second]),
        both=passing([d.A, second]),
        stationary_excess=c["chosen"]["excess"],
        remaining=str(allowance),
        minimum=str(low),
        shortfall=str(low - allowance),
        witness=sample,
    )
    return row, counts


def run():
    data = json.loads(d.OUT.read_text())
    source = data["source"]
    reference = {
        x: source["load_and_thirds"][str(x)][1]
        for x in sorted(set(sum(source["faces"], [])))
    }
    for x in [d.A, *data["supports"]]:
        reference[x] = 0
    (second,) = [k for k, v in reference.items() if v == -3]
    ids = list(reference)
    results = []
    total = np.zeros((len(ids), len(ids)), dtype=np.int64)
    for c in data["charts"]:
        row, counts = compare(c, reference, second)
        results.append(row)
        total += counts
    assert min(total.diagonal()) > 0
    witnesses = [
        [x, y]
        for i, x in enumerate(ids)
        for j, y in enumerate(ids)
        if i < j and not total[i, j]
    ]
    assert [d.A, second] in witnesses
    return dict(
        release=data["release"],
        run=data["run"],
        lead=data["lead"],
        manifest_sha256=data["manifest_sha256"],
        input_sha256=sha256(d.OUT.read_bytes()).hexdigest(),
        scope="Sharp terminal signed sums. No extra work. Necessary energy condition only.",
        reference={str(x): q for x, q in reference.items()},
        source=d.A,
        second=second,
        panels=results,
        accepting_one=total.diagonal().tolist(),
        excluding_pairs=witnesses,
    )


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--write"]):
        raise SystemExit("Use assertions and optionally --write")
    text = json.dumps(run(), indent=2) + "\n"
    if "--write" in sys.argv:
        OUT.write_text(text)
    else:
        assert text == OUT.read_text()
