"""Test a price invisible to one mobile lower using an existing parked upper."""

import json
from math import sin, sqrt
from pathlib import Path

import numpy as np
from scipy.linalg import expm
from scipy.optimize import brentq

from . import scale_action as first

OUT = Path(__file__).with_suffix(".json")
SUPPLIER = 1370899760


def pair(f):
    src = first.source()
    arm = next(x for x in src["settings"] if x["pattern"] == "uniform" and x["f"] == f)
    stock, _ = first.guide.guide(src, arm)
    sites = src["path"][-8:]
    assert [SUPPLIER, 1] in arm["wire"]["labels"]
    [inlet] = [x for x in arm["wire"]["held_links"] if x[:2] == [sites[3], SUPPLIER]]
    # The inlet points from 3 to the supplier. The upper goes against it.
    swap = first.guide.dynamics.swap_term(0, 1, inlet[2])
    assert (swap.left, swap.right, swap.flux) == (1, 0, inlet[2] + 1)
    links = [stock.edges.index((i, j)) for i, j in zip(sites, sites[1:])]
    flux = list(stock.fluxes[0])
    flux[links[3]] -= 1
    sector = first.guide.dynamics.Sector(
        stock.edges, dict.fromkeys(sites, 0) | {sites[0]: 5, sites[4]: 1}, flux
    )
    assert np.array_equal(
        np.subtract(sector.exterior, stock.exterior),
        [int(s == sites[3]) for s in stock.owners],
    )
    index = [
        sector.words.index(
            tuple(
                5 if s == sites[x] else 1 if s == sites[4 + y] else 0
                for s in sector.owners
            )
        )
        for x in range(2)
        for y in range(2)
    ]
    return sector, index, links


def observe(f, extra):
    sector, index, links = pair(f)
    x, y, z = np.array(sector.fluxes)[np.ix_(index, [links[j] for j in (0, 1, 4)])].T
    null = (x + y) ** 2 + (y + z) ** 2 + (x - z) ** 2
    assert null.tolist() == [18, 26, 18, 32]

    def run(active):
        h = sector._generator(active)
        assert not np.any(h[np.ix_(index, sorted(set(range(len(h))) - set(index)))])
        return abs(expm(-1j * (h[np.ix_(index, index)] + extra * np.diag(null)))) ** 2

    parked = run([links[0]])
    live = run(sector.layers[0])[:, 0].reshape(2, 2)
    return dict(
        parked=[parked[2, 0], parked[3, 1]],
        live=live.tolist(),
        covariance=np.linalg.det(live),
    )


def decode(parked, g, chi):
    def z(rate):
        def residual(u):
            w = sqrt(g * g + u)
            return (g * sin(w) / w) ** 2 - rate

        return brentq(residual, 0, 0.01, xtol=1e-15)

    return sum(
        z(row[1]) - z(row[0]) if f == -1 else z(row[0]) - z(row[1])
        for f, row in parked.items()
    ) / (18 * chi)


def predict(f, g, chi, xi):
    # Each two-site X is a bit flip. The common active price cancels.
    flips = np.array([[0, 1], [1, 0]])
    x, y = np.indices((2, 2))
    price = (6 * f + 9) * chi * x + (1 - 2 * f) * chi * y + xi * (8 * y + 6 * x * y)
    h = np.diag(price.ravel()) - g * (
        np.kron(flips, np.eye(2)) + np.kron(np.eye(2), flips)
    )
    return abs(expm(-1j * h)[:, 0].reshape(2, 2)) ** 2


def report():
    prior = json.loads(first.OUT.read_text())
    kernel, _, g, _ = first.calibrate(prior["controls"]["native"]["records"])
    chi = kernel[0, 0]
    cases = {}
    for name, extra in (("native", 0), ("control", 1 / 108)):
        direct = {f: observe(f, extra) for f in (-1, -2)}
        xi = decode({f: d["parked"] for f, d in direct.items()}, g, chi)
        for f, d in direct.items():
            d["forecast"] = predict(f, g, chi, xi).tolist()
        cases[name] = dict(coefficient=xi, trials=direct)
    return dict(
        manifest=prior["manifest"],
        packet=prior["packet"],
        supplier=SUPPLIER,
        sites=prior["holders"],
        exchange=g,
        chi=chi,
        cases=cases,
    )


if __name__ == "__main__":
    OUT.write_text(json.dumps(report(), indent=2, allow_nan=False) + "\n")
