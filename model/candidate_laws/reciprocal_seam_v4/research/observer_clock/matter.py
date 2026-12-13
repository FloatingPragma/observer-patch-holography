"""Obtain an address field action directly from the charges and the registered contacts."""

from itertools import product
from fractions import Fraction
from math import pi

import numpy as np
from scipy.linalg import expm

from ....reciprocal_seam.electric import CHARGE_THIRDS
from ...dynamics import Sector, RATE, PHASE_DENOMINATOR
from ...source import check_chart
from ..free_records.box import cli

H = Fraction(1, 3)
KAPPA = 18
G = pi / 4
SITES = (0, 16, 12)
EDGES = ((16, 12), (0, 16))
STOPS = (1, 2, 3, 4, 8, 16, 37)


def reduce_action(
    origin,
    marker,
    background,
    fields,
    odd=False,
    electric=H / (2 * KAPPA),
    idle=True,
    parity=True,
    constant=0.0,
):
    # A marker crossing a cut changes the field by its excess charge on
    # the side containing the first endpoint. No frequency fitted.
    excess = CHARGE_THIRDS[marker] - CHARGE_THIRDS[background]
    costs = []
    for (a, _), f in zip(EDGES, fields, strict=True):
        i = SITES.index(a)
        costs.append(
            [
                float(electric) * (f + excess * (int(j <= i) - int(origin <= i))) ** 2
                for j in range(3)
            ]
        )
    layers = []
    for k, (a, b) in enumerate(EDGES):
        i, j = SITES.index(a), SITES.index(b)
        basis = np.eye(3)
        d = basis[i] - basis[j]
        link = G * np.outer(d, d)
        if odd and parity:
            link += 2 * G * np.diag(1 - basis[i] - basis[j])
        price = np.sum(costs, axis=0) if idle else np.asarray(costs[k])
        layers.append(link + np.diag(price + constant * len(SITES)))
    return layers


def solution(origin, layers):
    gates = [expm(-1j * h) for h in layers]
    z = np.eye(3)[:, origin]
    samples = []
    for n in range(1, max(STOPS) + 1):
        z = gates[(n - 1) % len(gates)] @ z
        if n in STOPS:
            samples.append(z.copy())
    return np.array(samples)


def full(origin, marker, spectators, fields, odd):
    a, b = [i for i in SITES if i != SITES[origin]]
    s = Sector(
        EDGES, {SITES[origin]: marker, a: spectators[0], b: spectators[1]}, fields
    )
    lift = np.zeros((len(s.words), 3))
    for j, w in enumerate(s.words):
        word = [w[s.owners.index(i)] for i in SITES]
        k = word.index(marker)
        order = tuple(t for t in word if t != marker)
        lift[j, k] = -1 if odd and order != spectators else 1
    lift /= np.linalg.norm(lift, axis=0)
    return s, lift


def read(mounted=False):
    chart = check_chart(mounted)
    assert G == RATE and H / (2 * KAPPA) == Fraction(1, PHASE_DENOMINATOR)
    assert tuple(tuple(x["edge"]) for x in chart["contacts"]) == EDGES
    trials = {}
    for origin, kind in product(
        range(3), ("private", "even", "odd", "reverse_even", "reverse_odd")
    ):
        private = kind == "private"
        marker, pair = (2, (1, 1)) if private else (5, (0, 4))
        fields = (
            (-1, -2) if private else ((-3, 3) if kind.startswith("reverse") else (0, 0))
        )
        odd = kind.endswith("odd")
        args = origin, marker, pair[0], fields, odd
        layers = reduce_action(*args)
        z = solution(origin, layers)
        s, lift = full(origin, marker, pair, fields, odd)
        for k, h in enumerate(layers):
            np.testing.assert_allclose(
                s._generator(s.layers[k]) @ lift, lift @ h, atol=2e-15, rtol=0
            )
        for n, v in zip(STOPS, z, strict=True):
            np.testing.assert_allclose(
                s.evolve(n, lift[:, origin]), lift @ v, atol=2e-13, rtol=0
            )
        shifted = solution(origin, reduce_action(*args, constant=0.17))
        np.testing.assert_allclose(
            shifted,
            z * np.exp(-3j * 0.17 * np.array(STOPS))[:, None],
            atol=2e-13,
            rtol=0,
        )
        record = dict(
            origin=SITES[origin],
            kind=kind,
            links=list(fields),
            generators=[h.tolist() for h in layers],
            probabilities=(abs(z) ** 2).tolist(),
        )
        if origin == 1 and kind in ("even", "odd"):
            for name, setting in (
                ("no_idle", dict(idle=False)),
                ("no_parity", dict(parity=False)),
            ):
                alt = solution(origin, reduce_action(*args, **setting))
                record[name] = (abs(alt[:, 1]) ** 2).tolist()
        trials[f"{SITES[origin]}_{kind}"] = record
    return dict(
        level1=chart["manifest_sha256"],
        owners=list(SITES),
        counts=list(STOPS),
        h=str(H),
        kappa=KAPPA,
        g=G,
        electric=str(H / (2 * KAPPA)),
        trials=trials,
    )


if __name__ == "__main__":
    cli(read, __file__)
