"""Can receiver 8 distinguish an initial opening without using the timestamp?"""

from itertools import product
import json
from pathlib import Path

import numpy as np

from . import current, sky_flux

OUT = Path(__file__).with_suffix(".json")
TRIPLES = np.array(list(product((-1, 0, 1), repeat=3)))


def local(lo, hi, close, signs):
    """Try every transfer triple from the three incident contacts alone."""
    a, d = (lo + hi) / 2, (lo - hi) / 2
    if (d == 0).any():
        raise ValueError("tied offers")
    observed = (close - a) @ signs
    quiet = a * (np.sqrt(1 + 1 / (a**2 + d**2)) - 1)
    proposed = TRIPLES @ signs + quiet @ ((1 - TRIPLES**2) * signs).T
    return np.min(abs(observed[:, None] - proposed), axis=1)


def ring_edges(mesh, edge):
    rings = {}
    for corners, ids, _ in mesh.rings:
        for corner, row in zip(corners, ids, strict=True):
            if edge in row:
                rings[str(corner)] = list(map(int, row))
    selected = set().union(*rings.values())
    if len(rings) != 2 or len(selected) + 1 != sum(map(len, rings.values())):
        raise ValueError("rings must share only the tested seam")
    return sorted(selected), rings


def ring(lo, hi, close, mesh, edge):
    """Mask unrelated offers and reconstruct the first-opening force at this seam."""
    used, _ = ring_edges(mesh, edge)
    a, d = np.ones_like(lo), np.zeros_like(lo)
    a[:, used] = (lo[:, used] + hi[:, used]) / 2
    d[:, used] = (lo[:, used] - hi[:, used]) / 2
    if (d[:, used] == 0).any():
        raise ValueError("tied offers")
    angles = d * np.sqrt((1 + 1 / (a**2 + d**2)) / 3)
    force = []
    for angle in angles:
        links = current.reader.pulses(current.ports.H[mesh.port], angle)
        _, derivative = current.reader.loops_and_gradient(mesh, links)
        force.append(current.central(derivative)[edge])
    prediction = current.hypotheses(
        np.zeros(len(a)), a[:, edge], d[:, edge], np.array(force)
    )
    return np.min(abs(prediction - close[:, None]), axis=1)


def history(i, t):
    mesh = current.layout(i)
    incident = np.flatnonzero((mesh.pair == 8).any(axis=1))
    edge = int(np.flatnonzero((mesh.pair == [8, 11]).all(axis=1)).item())
    sign = np.where(mesh.pair[incident, 0] == 8, 1, -1)
    edges, rings = ring_edges(mesh, edge)
    lo, hi, close = (t[k] for k in ("lo", "hi", "close"))
    residual = local(lo[:, incident], hi[:, incident], close[:, incident], sign)
    single = ring(lo, hi, close[:, edge], mesh, edge)
    return dict(
        level=i["level"],
        incident=incident.tolist(),
        seam=edge,
        rings=rings,
        offer_pairs=len(edges),
        local=residual.tolist(),
        ring=single.tolist(),
    )


def margins(cases, key):
    later = [
        (x, name, j + 1)
        for name, case in cases.items()
        for j, x in enumerate(case[key])
        if j > 0
    ]
    first = [v[key][0] for v in cases.values()]
    value, name, write = min(later)
    return dict(
        first=len(first),
        later=len(later),
        largest_first=max(first),
        smallest_later=value,
        closest_start=name,
        closest_write=write,
    )


def report():
    cases = {str(seed): history(i, t) for _, seed, i, t in sky_flux.inputs()}
    return dict(local=margins(cases, "local"), ring=margins(cases, "ring"), cases=cases)


if __name__ == "__main__":
    data = report()
    print(data["local"], data["ring"])
    OUT.write_text(json.dumps(data, indent=2, allow_nan=False) + "\n")
