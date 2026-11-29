"""Compile and apply adjacent retained comparison exchanges on the published ports."""
from collections import deque
from functools import lru_cache

import numpy as np

from model.executable_model.carrier import federation


def owner_ring(board, length):
    neighbors = [set() for _ in range(board.cells)]
    for u, v in board.external:
        a, b = u // 12, v // 12
        neighbors[a].add(b)
        neighbors[b].add(a)
    distance = {0: 0}
    queue = deque([0])
    while queue:
        a = queue.popleft()
        for b in neighbors[a] - distance.keys():
            distance[b] = distance[a] + 1
            queue.append(b)

    def extend(path):
        a = path[-1]
        if len(path) == length:
            return path if 0 in neighbors[a] else None
        for b in sorted(neighbors[a] - set(path)):
            if distance[b] <= length - len(path):
                found = extend((*path, b))
                if found is not None:
                    return found
        return None

    path = extend((0,))
    if path is None:
        raise ValueError(f"no rooted simple {length}-cycle on {board.cells} owners")
    return path


def port_path(board, left, right):
    owners = {left // 12, right // 12}
    queue = deque([(left,)])
    visited = {left}
    while queue:
        path = queue.popleft()
        if path[-1] == right:
            return path
        for b in board.neighbours[path[-1]]:
            if b // 12 in owners and b not in visited:
                visited.add(b)
                queue.append((*path, b))
    raise ValueError("pair has no native corridor")


def transposition(board, enrolled, left, right):
    path = port_path(board, left, right)
    parked = []
    occupied = set(enrolled)
    owners = {left // 12, right // 12}
    for a in path[1:-1]:
        if a in occupied:
            b = next(b for b in board.neighbours[a] if b // 12 in owners and b not in path
                     and b not in occupied)
            parked.append((a, b))
            occupied.remove(a)
            occupied.add(b)
    advance = list(zip(path[:-2], path[1:-1]))
    for a, b in advance:
        occupied.remove(a)
        occupied.add(b)
    a, b = path[-2:]
    helpers = [x for x in board.neighbours[a] if x // 12 in owners and x not in occupied]
    x, z = helpers[:2]
    cross = [(a, x), (a, b), (a, z), (x, a), (a, b), (z, a)]
    steps = parked + advance + cross + advance[::-1] + parked[::-1]
    return {"logical": [left, right], "native_path": path, "primitive_swaps": steps}


@lru_cache
def route(level):
    board = federation(level)
    cells = owner_ring(board, 8 << level)
    left = [12 * c + 1 for c in cells]
    right = [12 * c for c in cells]
    payloads = set(left + right)
    n = len(cells)
    logical = list(zip(left, right)) + [(left[j], right[(j+1) % n])
                                        for parity in (0, 1) for j in range(parity, n, 2)]
    labels = np.arange(board.n)
    compilations = []
    for first, last in logical:
        item = transposition(board, payloads, first, last)
        expected = {a: labels[a] for a in payloads}
        expected[first], expected[last] = expected[last], expected[first]
        for a, b in item["primitive_swaps"]:
            if b not in board.neighbours[a] or ((labels[a] in payloads) == (labels[b] in payloads)):
                raise ValueError("primitive lacks a native edge with opposite live tags")
            labels[a], labels[b] = labels[b], labels[a]
        if any(labels[a] != expected[a] for a in payloads):
            raise ValueError("route changed an unintended prepared payload")
        compilations.append(item)
    return {"board": board, "cells": cells, "A": left, "B": right, "swaps": compilations,
            "permutation": labels, "primitives": sum(len(c["primitive_swaps"]) for c in compilations)}


def evolve(prepared, coin, guide, transport=True):
    """One successful logical period including both divider amplitudes, on port arrays."""
    marked = prepared @ coin.T
    board = guide["board"]
    field = np.zeros((board.n, 2), complex)
    field[guide["B"], 0] = .5 * marked[:, 0]
    field[guide["A"], 1] = .5 * marked[:, 1]
    if transport:
        field = field[guide["permutation"]]
    return .5 * (field[guide["A"]] + field[guide["B"]])
