"""A complete record of one colour contact, read in time or across the pair."""

import json
from math import log, pi
from pathlib import Path

import numpy as np

from . import mechanical as m
from . import score_clock

OUT = Path(__file__).with_suffix(".json")
UNIT = 10**10
pack = score_clock.pack
ODD = m.t.src.o.patch.a.ODD
LN2 = log(2)


def effects(theta=pi / 2):
    """Return the two 9-label instruments, conditional on basis and orientation.

    j=0 is agreement. j=1 is a change of the first reading or a successor.
    j=2 is the remaining possible relation. x is always retained.
    """
    turn = np.eye(9) + np.expm1(-1j * theta) * ODD
    out = np.zeros((2, 4, 2, 3, 3, 9, 9), complex)
    for k, rays in enumerate(np.array(list(m.settings())).reshape(4, 3, 3, 3)):
        for x, ray in enumerate(rays):
            first = np.kron(ray, np.eye(3))
            other = np.eye(3) - ray
            joint = [np.kron(ray, ray), np.kron(other, ray), np.kron(ray, other)]
            for j, end in enumerate(joint):
                marked = turn @ first
                out[0, k, :, x, j] = marked.conj().T @ end @ marked
                for hand, sign in enumerate((1, -1)):
                    final = np.kron(ray, rays[(x + sign * j) % 3])
                    out[1, k, hand, x, j] = turn.conj().T @ final @ turn
    return out


def entropy(table):
    # Last two axes are the first colour and its refinement.
    return -(table * np.log(np.maximum(table, 1e-300))).sum(axis=(-1, -2))


def readings(table):
    """Return conditional mean entropies, conditioning before averaging."""
    reduced = np.stack([table[..., 1], table[..., 0] + table[..., 2]], axis=-1)
    h = entropy(reduced)
    full = entropy(table)
    change = table[..., 1].sum(axis=-1)
    return np.stack([change, h, full - h, LN2 * (1 - change)], axis=-1).mean(
        axis=(-3, -2)
    )


def slopes(table, ref):
    delta = table - ref
    full = -(delta * np.log(ref)).sum(axis=(-1, -2))
    yes = delta[..., 1]
    no = delta[..., 0] + delta[..., 2]
    bulk = -(yes * np.log(ref[..., 1]) + no * np.log(ref[..., 0] + ref[..., 2])).sum(
        axis=-1
    )
    return np.stack([bulk, full - bulk], axis=-1).mean(axis=(-3, -2))


def release(rho, layers, count=5):
    """Both contacts in each matching. Fresh copies at each stop."""
    pairs = []
    for t in range(count):
        for i in [0, 2] if t % 2 == 0 else [3, 1]:
            pairs.append(m.t.src.o.region(rho, i, 2))
        turn = layers[t % 2]
        rho = turn @ rho @ turn.conj().T
    return np.array(pairs)


def prepare():
    yield "independent", np.eye(243) / 243
    for sign, name in [(1, "plus"), (-1, "minus"), (0, "unread")]:
        rho = np.zeros((243, 243), complex)
        rho[1, 1] = rho[9, 9] = 0.5
        rho[9, 1] = -0.5j * sign
        rho[1, 9] = 0.5j * sign
        yield name, rho
    for name, v in zip(("U", "X", "Y"), score_clock.launches(), strict=True):
        yield name, np.outer(v, v) / (v @ v)


def probabilities(pairs, meters):
    table = np.einsum("...ij,tji->t...", meters, pairs, optimize=True).real
    assert abs(table.sum(axis=(-1, -2)) - 1).max() < 2e-12 and table.min() > -2e-12
    return np.maximum(0, table)


def read():
    chart = m.t.src.shared_relays.preparation(4)
    _, layers = m.t.src.inputs()
    operators = effects()
    kicks = m.effects()
    rows = {}
    ref = probabilities(np.eye(9)[None] / 9, operators)
    assert abs(ref - 1 / 9).max() < 1e-13
    weights = m.t.WINDOW.ravel()
    for name, rho in prepare():
        pairs = release(rho, layers)
        table = probabilities(pairs, operators)
        hits = np.einsum("ijb,tbj->ti", kicks, pairs).real
        sign = hits[:, 0] - hits[:, 1]
        odd = np.einsum("ij,tji->t", ODD, pairs).real
        assert abs(sign - (3 * odd - 1) / 6).max() < 1e-12
        slope = slopes(table, ref)
        assert (
            abs(slope - sign[:, None, None] * np.array([1, -1]) * LN2 / 2).max() < 1e-12
        )
        summary = readings(table)
        assert abs(summary[:, :, 0] - (1 + odd[:, None]) / 4).max() < 1e-12
        dilution = readings(0.99 * ref + 0.01 * table)
        # Full 8 settings on the two sides of link 4 at the B contact.
        fourth = 2
        rows[name] = dict(
            changes=pack(summary[:, :, 0]),
            signed_hit=pack(hits),
            odd=pack(odd),
            last_link=dict(
                words=pack(table[fourth]),
                slopes=pack(slope[fourth]),
                unscaled=pack(summary[fourth]),
                one_percent=pack(dilution[fourth]),
            ),
            score=pack(weights @ odd),
            pooled_slope=pack(np.einsum("t,tab->ab", weights, slope) / weights.sum()),
        )
    controls = {}
    for label, angle in [
        ("off", 0),
        ("half", pi / 2),
        ("reverse", -pi / 2),
        ("full", pi),
    ]:
        table = probabilities(np.eye(9)[None] / 9, effects(angle))[0]
        controls[label] = pack(table.sum(axis=-2).mean(axis=(1, 2)))
    return dict(
        chart=chart,
        unit=UNIT,
        alphabet=["both", "second", "first"],
        instrument=["time", "across"],
        statistics=["change", "bulk", "conditional", "ceiling"],
        weights=weights.tolist(),
        cases=rows,
        controls=controls,
        geometric_area=None,
        proper_volume=None,
        gravitational_strength=None,
    )


if __name__ == "__main__":
    print(json.dumps(read(), indent=2))
