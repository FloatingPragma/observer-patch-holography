"""Compare predictions with individual records, excluding all opening copies."""

from collections import defaultdict
from itertools import combinations

from .. import reader
from ...motion.chart import links

HOMES = (25, 40)
RULES = ("echo", "relay")


def forecast(near, path, rule):
    """Polynomial recursion on the chart. One bit per home per publication."""
    earlier = recent = 0
    fields = []
    for address, in path[:11]:
        word = 1 << (address//3)
        for h, row in enumerate(near):
            if sum((recent >> j) & 1 for j in row) % 2:
                word ^= 1 << h
        if rule == "echo":
            word ^= recent ^ earlier
        elif rule != "relay":
            raise ValueError(rule)
        earlier, recent = recent, word
        fields.append(word)
    return tuple(fields)


def history(fields, h, stop):
    return sum(((x >> h) & 1) << i for i, x in enumerate(fields[:stop]))


def archive(near):
    edges = links(near)
    for rule in RULES:
        for i in range(len(edges)):
            for tag in (-1, 1):
                path = reader.path(edges, i, tag)
                yield (rule, i, tag), (forecast(near, path, rule), path)


def lookups(near, catalogue):
    direct, angular = {}, {}
    for h in HOMES:
        whole, own = defaultdict(list), defaultdict(list)
        for case, (fields, _) in catalogue.items():
            local = history(fields, h, 10)
            other = tuple(history(fields, j, 9) for j in near[h] if j != 44)
            whole[local, other].append(case)
            if case[1] == 0:
                own[local].append(case)
        direct[h], angular[h] = dict(whole), dict(own)
    return direct, angular


def read(near, h, book):
    """Use only the home and its direct receipts. No shared author."""
    own = sum((book[r][0][0] < 0) << (r-1) for r in range(1, 11))
    heard = tuple(sum((book[r][1][i][0] < 0) << (r-2) for r in range(2, 11))
                  for i, peer in enumerate(near[h]) if peer != 44)
    return own, heard


def distinguish(near, catalogue, stop):
    """Count all combined records for Echo with no excluded neighbours."""
    launches = [fields for (rule, _, _), (fields, _) in catalogue.items() if rule == "echo"]
    codes = [[history(fields, h, stop) for fields in launches] for h in range(80)]
    groups = []
    for h, peers in enumerate(near):
        mask = (1 << (stop-1))-1
        view = [(v, a & mask, b & mask, c & mask) for v, a, b, c in zip(
            codes[h], *(codes[j] for j in peers), strict=True)]
        labels = {row: i for i, row in enumerate(view)}
        groups.append([labels[row] for row in view])
    return sum(len(set(zip(a, b, strict=True))) == len(launches)
               for a, b in combinations(groups, 2))
