"""One delayed electric leg, two stopped mixtures, a conditional Wick ratio."""

import json
import sys
from hashlib import sha256
from math import comb, sqrt, pi
from pathlib import Path

import numpy as np
from sympy import Matrix

from ...dynamics import Sector
from . import rail_match as rm

OUT = Path(__file__).with_suffix(".json")
STOPS = (1, 5)
FILTERS = {"write_two": (1, 0), "increment": (-9, 1)}
EPS = 0.00031
POWERS = [[k - j, j] for k in range(5) for j in range(k + 1)]


def extract(path):
    raw = path.read_bytes()
    assert sha256(raw).hexdigest() == rm.PRODUCTS
    data = json.loads(raw)
    assert data.pop("powers") == POWERS
    for panel in data["panels"].values():
        panel.pop("matched")
        rows = panel.pop("sums")
        assert all(row[0] == data["shots"] for row in rows)
        panel["squares_fourths"] = [rows[t][3:6] + rows[t][10:15] for t in STOPS]
    return dict(product_sha256=rm.PRODUCTS, **data)


def populations(faces, rail):
    ids = [faces["homes"][key] for key in rm.NAMES]
    edges = sorted(rail["edges"], key=lambda e: e[-1])
    g = Sector(
        [(ids[i], ids[j]) for i, j, *_ in edges],
        {x: int(x == ids[0]) for x in ids},
        [0] * 10,
    )
    assert len(g.layers) == 5
    slots = [ids.index(g.owners[w.index(1)]) for w in g.words]
    return [abs(g.evolve(5 * n)[np.argsort(slots)]) ** 2 for n in STOPS]


def ranks(xy):
    # Columns ordered by total degree. Work over exact rational numbers.
    design = Matrix([[x**i * y**j for i, j in POWERS] for x, y in xy])
    return [design[:7, :6].rank(), design[:7, 10:].rank(), design.rank()]


def filtered(row, a, b):
    def moment(k, terms):
        return sum(comb(k, j) * a ** (k - j) * b**j * t for j, t in enumerate(terms))

    return moment(2, row[:3]), moment(4, row[3:])


def comparison(xy, series, probabilities, shots, a, b):
    v = [a * x + b * y for x, y in xy]
    results = []
    for stop, row, p in zip(STOPS, series, probabilities, strict=True):
        cap = max(map(abs, v[:3] if stop == 1 else v))
        assert cap > 0 and (stop > 1 or np.count_nonzero(p[3:]) == 0)
        s, t = filtered(row, a, b)
        m2, m4 = s / (shots * cap**2), t / (shots * cap**4)
        u = np.asarray(v) / cap
        exact2, exact4 = float(p @ u**2), float(p @ u**4)
        assert max(abs(exact2 - m2), abs(exact4 - m4)) < EPS < m2
        factor = shots * t / s**2
        results.append(
            dict(
                stop=stop,
                cap=cap,
                factor=factor,
                canonical_ratio=2 * pi * factor / sqrt(3),
                forecast=exact4 / exact2**2,
                bounds=[(m4 - EPS) / (m2 + EPS) ** 2, (m4 + EPS) / (m2 - EPS) ** 2],
            )
        )
    early, late = results
    lo, hi = early["bounds"]
    return dict(
        stops=results,
        held=late["factor"] / early["factor"],
        held_bounds=[late["bounds"][0] / hi, late["bounds"][1] / lo],
    )


def report(data):
    faces, rail = (json.loads(f.read_text()) for f in (rm.FACES, rm.OUT))
    assert data["product_sha256"] == rm.PRODUCTS == rail["product_sha256"]
    assert data["signals_sha256"] == faces["rail_sha256"]
    assert data["manifest_sha256"] == faces["runs"][data["run"]]
    assert data["shots"] == 2**26 and data["gains"] == [162, 1458]
    p = populations(faces, rail)
    panels = {}
    for name, *_, held in rm.forecast(faces, rail):
        panel = data["panels"][name]
        assert panel["tap"] == rail["panels"][name]["tap"]
        scaled = held[:, 1:] * data["gains"]
        xy = np.rint(scaled).astype(int).tolist()
        assert np.max(abs(scaled - xy)) < 1e-9
        panels[name] = {
            "ranks": ranks(xy),
            **{
                key: comparison(xy, panel["squares_fourths"], p, data["shots"], *pair)
                for key, pair in FILTERS.items()
            },
        }
    return dict(extract=data, panels=panels)


if __name__ == "__main__":
    source = (
        extract(Path(sys.argv[1]))
        if len(sys.argv) > 1
        else json.loads(OUT.read_text())["extract"]
    )
    OUT.write_text(json.dumps(report(source), indent=2) + "\n")
