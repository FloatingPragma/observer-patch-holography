"""Identify the signed slow response from clock coincidences on the measured graph."""

import gzip
from itertools import combinations, product
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent


def stamps(data, trial, side):
    # No chamber lookup, command trace or matrix label. Each panel reads six books.
    def position(j, i, v, p):
        ports = data["roster"][str(v)][1]
        ticket = 3 + ports.index(data["rims"][j][i])
        mark = 3 + ports.index(p)
        w = bytes.fromhex(trial["books"][str(v)])
        assert len(w) == 8 and w.count(ticket) == 1 and w.count(mark) == 7
        return w.index(ticket)

    return tuple(tuple(position(j, *arm) for arm in arms[2*side:2*side+2])
                 for j, (_, arms) in enumerate(data["layout"]))


def graph(data, side):
    plan = (HERE / "THREE_PLAN.md").read_text(encoding="utf-8")
    inputs = [""] + plan.split("```text\n")[1].splitlines()[0].split()
    trials = data["forward"]
    vertices = [stamps(data, trials[w], side) for w in inputs]
    assert len(set(vertices)) == 120
    index = {x: j for j, x in enumerate(vertices)}
    a, b = [tuple(index[stamps(data, trials[w+c], side)] for w in inputs) for c in "AB"]
    assert sorted(a) == sorted(b) == list(range(120))
    # Transport the observed A action into each observed frame.
    family = [a]
    for x in family:
        for y in (a, b):
            next_turn = [0]*120
            for i in range(120):
                next_turn[y[i]] = y[x[i]]
            if tuple(next_turn) not in family:
                family.append(tuple(next_turn))
    neighbours = [tuple(sorted(row)) for row in zip(*family, strict=True)]
    assert all(len(set(row)) == 12 and all(i in neighbours[j] for j in row)
               for i, row in enumerate(neighbours))
    z = tuple(b[b[b[b[b[i]]]]] for i in range(120))
    assert all(z[j] == i and j != i for i, j in enumerate(z))
    assert all(tuple(sorted(z[j] for j in row)) == neighbours[z[i]]
               for i, row in enumerate(neighbours))
    return vertices, neighbours, z


def project(f, rows, z):
    def shift(v, n):
        return [n*x + sum(v[i] for i in row) for x, row in zip(v, rows, strict=True)]

    diff = [f[i]-f[j] for i, j in enumerate(z)]
    v = shift(shift(diff, -2), 3)
    # The integer pair denotes a + b phi, with phi^2 = phi + 1.
    a = shift(v, 0)
    assert shift(a, 6) == [36*x for x in v]
    return tuple(zip(a, [6*x for x in v], strict=True))

def analyse(vertices, rows, z):
    # Check the operator on each input. A trace check fixes its rank
    # because it is zero off the chosen eigenspace and scalar there.
    diag = []
    for i in range(120):
        col = project([int(k == i) for k in range(120)], rows, z)
        assert all(col[z[j]] == (-a, -b) for j, (a, b) in enumerate(col))
        diag.append(col[i])
    assert tuple(map(sum, zip(*diag, strict=True))) == (-5760, 4320)

    # Every reader of a pair of rooms is a sum of these indicators.
    for i, size in enumerate((24, 40, 40)):
        sub = [v[:i] + v[i+1:] for v in vertices]
        assert len(set(sub)) == size
        for answer in set(sub):
            assert set(project([x == answer for x in sub], rows, z)) == {(0, 0)}

    raw, channels = [], []
    for indices in product((0, 1), repeat=3):
        event = [int(len({row[j][k] for j, k in enumerate(indices)}) == 1) for row in vertices]
        raw.append(event)
        channels.append(project(event, rows, z))

    def count(fields, selection):
        return len(set(zip(*(fields[j] for j in selection), strict=True)))

    best = [max(count(channels, choice) for choice in combinations(range(8), n))
            for n in (1, 2, 3)]
    choice = (0, 4, 5)
    assert count(channels, choice) == 120
    return best, [sum(x) for x in raw], count(raw, choice), count(raw, range(8))


def main():
    data = json.loads(gzip.decompress((HERE / "three.json.gz").read_bytes()))
    left = graph(data, 0)
    right = graph(data, 1)
    assert left[1:] == right[1:]
    assert analyse(*left) == ([21, 112, 120], [4, 0, 0, 3, 6, 9, 9, 9], 4, 7)
    assert analyse(*right) == ([37, 116, 120], [7, 2, 2, 0, 5, 6, 4, 2], 4, 8)
    print("All pair contrasts vanish. Three filtered coincidences separate 120 on each panel.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
