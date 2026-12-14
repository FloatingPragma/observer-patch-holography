"""Action derivatives and stationary entropy at the three-contact probe junction."""

import argparse
from hashlib import sha256
import json
from math import atanh, hypot, pi
from pathlib import Path

import numpy as np
from scipy.linalg import expm, schur
from scipy.optimize import brentq
from scipy.special import softmax

from ..row_27 import neighbour_phase as probe
from . import screening

OUT = Path(__file__).with_suffix(".json")
UNIT = 10**12


def basis():
    guide = probe.arm(False, True)
    h = np.stack([guide._generator(layer) for layer in guide.layers])
    a, b, c = [expm(-1j * v) for v in h]
    step = c @ b @ a
    schur_form, lines = schur(step, output="complex")
    order = np.argsort(-np.angle(schur_form.diagonal()))
    lines = lines[:, order]
    factors = schur_form.diagonal()[order]
    assert np.linalg.norm(step @ lines - lines * factors) < 1e-13
    phases = [lines, a @ lines, b @ a @ lines]
    return guide, h, phases, factors


def records():
    guide, h, phases, factors = basis()
    stock = np.array(guide.words)
    square = np.sum(np.array(guide.fluxes) ** 2, axis=1)
    rows = []
    for j, r in enumerate(phases):
        counts = abs(r) ** 2
        odd = np.sum(abs(r - r[guide.swaps[j]]) ** 2, axis=0) / 4
        rows.append(
            [
                square @ counts,
                odd,
                (stock[:, 0] == 1) @ counts,
                (stock[:, 1] == 4) @ counts,
            ]
        )
    rows = np.array(rows)
    energy = rows[:, 0, :] / 108 + pi * rows[:, 1, :] / 2
    assert (
        np.max(
            abs(
                energy
                - np.array(
                    [
                        (r.conj().T @ z @ r).diagonal()
                        for z, r in zip(h, phases, strict=True)
                    ]
                )
            )
        )
        < 1e-13
    )
    assert np.max(abs(energy[0] - energy[1])) < 1e-12
    return factors, rows, energy


def weights(prices, beta):
    avg = prices.mean(axis=0)
    switch = prices[2] - prices[0]

    def populations(y):
        return softmax(-beta * avg - y * switch)

    gamma = brentq(lambda y: switch @ populations(y), 0, 100, xtol=1e-14)
    return gamma, populations(0), populations(gamma)


def ints(v):
    return np.rint(UNIT * np.asarray(v)).astype(np.int64).tolist()


def read():
    raw = probe.OUT.read_bytes()
    assert json.loads(raw) == probe.run()
    factors, rows, prices = records()
    chi = screening.CHI
    w = hypot(pi / 4, chi / 2)
    beta = atanh(chi / (2 * w)) / w
    gamma, unconstrained, balanced = weights(prices, beta)

    def bank(p):
        return dict(
            weights=ints(p), measurements=ints(rows @ p), mean_work=ints(prices @ p)
        )

    return dict(
        source_sha256=sha256(raw).hexdigest(),
        unit=UNIT,
        edges=[list(x) for x in probe.EDGES],
        columns=["electric_square_sum", "odd", "colour_917", "upper_919"],
        sweep_angles=ints(-np.angle(factors)),
        readings_per_line=ints(rows.transpose(2, 0, 1)),
        price_per_line=ints(prices.T),
        beta=round(UNIT * beta),
        gamma=round(UNIT * gamma),
        equal_visits=bank(unconstrained),
        constrained=bank(balanced),
        measured_gravity=None,
    )


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--write", action="store_true")
    result = read()
    if cli.parse_args().write:
        OUT.write_text(json.dumps(result, indent=2) + "\n")
    assert result == json.loads(OUT.read_bytes())
    print(result["equal_visits"]["mean_work"], result["constrained"]["mean_work"])
