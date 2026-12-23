"""Identify the name of each local slot by carrying its label round contact loops."""

from itertools import permutations
import numpy as np
from .surface_fit import surface


def register(connection):
    mate = connection.mate
    rings = surface(mate)
    n = len(mate) // 3
    incident = [set() for _ in range(n)]
    slots = connection.slots()
    for r, cycle in enumerate(rings):
        for d in cycle:
            incident[d // 3].add(r)
    if any(len(s) != 3 for s in incident):
        raise ValueError("Wrong number of rings")
    valid = []
    for base in permutations(sorted(incident[0])):
        labels = {0: base}
        todo = [0]
        while todo:
            i = todo.pop()
            for d in range(3 * i, 3 * i + 3):
                j = mate[d] // 3
                if len(incident[i] & incident[j]) != 2:
                    raise ValueError("Need two shared corners")
                (other,) = incident[j] - incident[i]
                target = [None] * 3
                for k, r in enumerate(labels[i]):
                    target[slots[d, k]] = r if r in incident[j] else other
                target = tuple(target)
                if j not in labels:
                    labels[j] = target
                    todo.append(j)
                elif labels[j] != target:
                    break
            else:
                continue
            break
        else:
            valid.append(np.array([labels[i] for i in range(n)]))
    return rings, valid


def check_labels(s, lanes, slots, rings, labels):
    names = lanes[:, 0] // 3
    shared = []
    for cycle in rings:
        common = set.intersection(*(set(s.homes[names[d // 3]]) for d in cycle))
        if len(common) != 1:
            raise ValueError("Ring has no unique vertex")
        shared.append(common.pop())
    if not np.array_equal(np.array(shared)[labels], s.homes[names[:, None], slots]):
        raise ValueError("Failed corner registration")
