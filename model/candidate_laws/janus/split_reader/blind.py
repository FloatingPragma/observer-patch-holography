"""Freeze a distance prediction using only the three disclosed question rows."""

from collections import defaultdict
from itertools import combinations, combinations_with_replacement, permutations, product
from math import log, sqrt

LABELS = range(12)
ANCHORS = (0, 1, 4)


def measure(books, slot, allowed):
    counts = defaultdict(lambda: [0, 0])
    for book in books:
        for triple in book:
            (i, first), (j, second) = triple[slot:slot+2]
            if allowed(i, j):
                row = counts[tuple(sorted((i, j)))]
                row[0] += 1
                row[1] += first*second
    return dict(counts)


def classify(i, j, samples):
    n, total = samples.get(tuple(sorted((i, j))), (0, 0))
    if not n or not total or (i == j and total != n):
        raise ValueError("Missing or unresolved calibration")
    return 0 if i == j else 6 if total == -n else 2 if total > 0 else 4


def completions(dist, anchors, rows):
    """Enumerate possible distance tables, quotienting out global symmetries."""
    def partition(signatures):
        groups = defaultdict(list)
        for label, signature in enumerate(signatures):
            groups[signature].append(label)
        return groups

    target = partition(tuple(rows[i][j] for i in anchors) for j in LABELS)
    tables = set()
    for chosen in permutations(LABELS, len(anchors)):
        if any(dist[u][v] != rows[i][j]
               for i, u in zip(anchors, chosen) for j, v in zip(anchors, chosen)):
            continue
        model = partition(tuple(dist[u][v] for u in chosen) for v in LABELS)
        if target.keys() != model.keys() or any(len(group) != len(model[key])
                                                 for key, group in target.items()):
            continue
        for matching in product(*(permutations(model[key]) for key in target)):
            assignment = {j: v for group, values in zip(target.values(), matching, strict=True)
                          for j, v in zip(group, values, strict=True)}
            tables.add(tuple(tuple(dist[assignment[i]][assignment[j]] for j in LABELS)
                             for i in LABELS))
    return tables


def disclose(dist, books, anchors):
    counts = measure(books, 0, lambda i, j: i in anchors or j in anchors)
    rows = {i: [classify(i, j, counts) for j in LABELS] for i in anchors}
    return counts, rows, completions(dist, anchors, rows)


def calibrate(dist, books):
    counts, rows, possible = disclose(dist, books, ANCHORS)
    if len(possible) != 1:
        raise ValueError(f"{len(possible)} compatible tables")
    table, = possible
    withheld = [i for i in LABELS if all(rows[a][i] not in (0, 6) for a in ANCHORS)]
    if len(withheld) != 6:
        raise ValueError("Expected three independent anchors")
    return dict(withheld=withheld, table=table,
                two_rows=[len(completions(dist, pair, rows)) for pair in combinations(ANCHORS, 2)],
                calibration=[[i, j, *counts[i, j]] for i, j in sorted(counts)])


def interval(n, total):
    if not n:
        return [-1, 1]
    eps = sqrt(2*log(520)/n)
    return [max(-1, total/n-eps), min(1, total/n+eps)]


def score(prediction, books):
    table, hidden = prediction["table"], prediction["withheld"]
    counts = measure(books, 1, lambda i, j: i in hidden and j in hidden)
    swap = dict(zip(hidden, [hidden[1], hidden[0], *hidden[2:]], strict=True))
    rows = []
    size = contrast = control = same = 0
    for i, j in combinations_with_replacement(hidden, 2):
        n, total = counts.get((i, j), (0, 0))
        d = table[i][j]
        rows.append([i, j, d, n, total])
        if d in (2, 4):
            sign = 1 if d == 2 else -1
            changed = 1 if table[swap[i]][swap[j]] == 2 else -1
            size += n
            contrast += sign*total
            control += changed*total
            same += sign == changed
    return dict(rows=rows, pooled=[size, contrast], swapped=control, unchanged=same)
