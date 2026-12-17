"""Sealed copies for local inference and fresh remote validation on v5."""

import json
from pathlib import Path

import numpy as np
from scipy.linalg import expm

from ..... import dynamics as law
from ..echo.acquire import LABELS, setup, shots

HERE = Path(__file__).resolve().parent
CHECK = [(1112, -4), (1104, 0)]
SEED = 202612170919


def register():
    reg, seen = setup()
    reg.pop("runs")
    return reg, seen


def panels(reg, seed):
    return {
        f"new{i:02}": v
        for i, v in enumerate(
            np.random.default_rng(seed)
            .integers(-4, 5, (16, len(reg["order"])))
            .tolist()
        )
    }


def native(reg, h, fields, sender, j, visits):
    """Sample the one-tag operator on the law's own basis and interaction order."""
    sites = reg["sites"]
    tree = reg["trees"][h]
    contacts = [tuple(map(sites.index, reg["order"][k][1:])) for k in tree]
    flux = [fields[k] for k in tree]
    tag, other = LABELS[j]
    start = sites.index(sender)
    initial = [other] * len(sites)
    initial[start] = tag
    [((after, links, records), w)] = law.primary(initial, contacts, flux).items()
    assert after == tuple(initial) and links == tuple(flux) and w == 1
    assert len(records) == 14
    s = law.Sector(contacts, dict(enumerate(after)), links)
    order = [word.index(tag) for word in s.words]
    assert sorted(order) == list(range(len(sites)))
    v = np.eye(len(order), dtype=complex)[order.index(start)]
    active = [any(start in contacts[k] for k in layer) for layer in s.layers]
    assert sum(active) == 1
    gates = [expm(-1j * s._generator(layer)) for layer in s.layers]
    rows = []
    for _ in range(visits):
        for visit, u in zip(active, gates, strict=True):
            v = u @ v
            if visit:
                rows.append((abs(v[np.argsort(order)]) ** 2).tolist())
    return rows


def local(reg, profiles, seed):
    rng = np.random.default_rng(seed)
    sender = 1104
    i = reg["sites"].index(sender)
    return {
        name: [
            [
                [shots(rng, row[i]) for row in native(reg, h, fields, sender, j, 8)]
                for j in (3, 4)
            ]
            for h in (0, 1)
        ]
        for name, fields in profiles.items()
    }


def holdout(reg, profiles, seed):
    rng = np.random.default_rng(seed)
    result = {}
    for name, fields in profiles.items():
        data = []
        for h in (0, 1):
            for sender, j in CHECK:
                rows = native(reg, h, fields, sender, j, 13)
                data.extend([[shots(rng, p) for p in rows[t]] for t in (8, 12)])
        result[name] = data
    return result


def read(name):
    return json.loads((HERE / name).read_text())


def save(name, value):
    with (HERE / name).open("x") as f:
        f.write(json.dumps(value, separators=(",", ":")) + "\n")
