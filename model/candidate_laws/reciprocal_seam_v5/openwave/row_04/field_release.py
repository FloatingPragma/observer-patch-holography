"""One charge contrast on the twelve post-pass World paths."""

import json
from math import isfinite, pi, sqrt
from operator import index

import numpy as np
from scipy.linalg import expm

from .field_sites import cases


def _contacts(case):
    """All active internal contacts ordered by their recorded priority."""
    keys = case["keys"]
    order = []
    for i, name in enumerate(keys):
        for k, peer in enumerate(case["peers"][i]):
            if not case["edges"][i][k]:
                continue
            j = keys.index(peer)
            slot = case["slots"][i][k]
            inverse = case["peers"][j].index(name)
            if not (
                slot > 0
                and case["edges"][j][inverse]
                and case["slots"][j][inverse] == slot
                and case["E"][i][k] == case["E"][j][inverse] == 0
            ):
                raise ValueError("Expected a reciprocal blank internal link")
            if i < j:
                order.append((slot, i, j))
    return sorted(order)


def layout(case):
    """Return tag, earliest incident peer and layered edges in case-key order."""
    keys = case["keys"]
    tag = keys.index(case["tag"])
    bg, q = case["bg"], case["tag_charge"]
    if (
        bg not in (-3, 0)
        or q not in (-3, 0, 1)
        or q == bg
        or case["L"] != [1] * len(keys)
        or case["q"] != [q if i == tag else bg for i in range(len(keys))]
    ):
        raise ValueError("Expected one contrast against identical single stocks")
    layers = []
    ready = [0] * len(keys)
    partner = None
    contacts = _contacts(case)
    for _, i, j in contacts:
        if partner is None and tag in (i, j):
            partner = j if tag == i else i
        t = max(ready[i], ready[j])
        if t == len(layers):
            layers.append([])
        layers[t].append((i, j))
        ready[i] = ready[j] = t + 1
    if partner is None or len(contacts) != len(keys) - 1:
        raise ValueError("Expected a nontrivial tree")
    return tag, partner, tuple(map(tuple, layers))


def gates(case):
    """World field propagators in key order. All internal links accrue price at every layer."""
    tag, _, layers = layout(case)
    size = len(case["keys"])
    neighbors = [set() for _ in range(size)]
    for layer in layers:
        for i, j in layer:
            neighbors[i].add(j)
            neighbors[j].add(i)
    distance = {tag: 0}
    queue = [tag]
    for i in queue:
        for j in neighbors[i]:
            if j not in distance:
                distance[j] = distance[i] + 1
                queue.append(j)
    if len(distance) != size:
        raise ValueError("Disconnected release")
    delta = case["tag_charge"] - case["bg"]
    price = np.array([distance[i] for i in range(size)]) * (delta**2 / 108)
    turns = []
    for layer in layers:
        h = np.diag(price)
        for i, j in layer:
            h[i, i] += pi / 4
            h[j, j] += pi / 4
            h[i, j] = h[j, i] = -pi / 4
        turns.append(expm(-1j * h))
    return tuple(turns)


def launch(case, theta=None, *, partner=None):
    """Sharp archive branch by default. A phase prepares the dressed adjacent alternative."""
    tag, default, layers = layout(case)
    peer = default if partner is None else index(partner)
    if not any({tag, peer} == set(edge) for layer in layers for edge in layer):
        raise ValueError("Expected an eligible neighbor of the tag")
    v = np.zeros(len(case["keys"]), complex)
    if theta is None:
        v[tag] = 1
    else:
        if not isfinite(theta):
            raise ValueError("Expected a finite phase in radians")
        v[tag], v[peer] = 2 / sqrt(5), np.exp(1j * theta) / sqrt(5)
    return v


def readings(case, theta=None, *, copied=False, stops=24, partner=None):
    """Rows 0..stops are full-list endpoints. The copy control reads every layer."""
    stops = index(stops)
    if stops < 0:
        raise ValueError("Expected a nonnegative list count")
    v = launch(case, theta, partner=partner)
    rho = np.outer(v, v.conj())
    turns = gates(case)
    out = [np.diag(rho).real]
    for _ in range(stops):
        for u in turns:
            rho = u @ rho @ u.conj().T
            if copied:
                rho = np.diag(np.diag(rho))
        out.append(np.diag(rho).real)
    return np.array(out)


if __name__ == "__main__":
    print(
        json.dumps(
            [
                {
                    "keys": c["keys"],
                    "sharp": readings(c).tolist(),
                    "copied": readings(c, copied=True).tolist(),
                }
                for c in cases()
            ]
        )
    )
