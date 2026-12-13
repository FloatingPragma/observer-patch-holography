"""Pull back different menus of port probes to one launch reference."""

import argparse
from itertools import pairwise
import json
from math import pi
from pathlib import Path

import numpy as np

from ....reciprocal_seam.electric import CHARGE_THIRDS, swap_term
from ...charts import booked_generators, lifts, pulse
from ..work.source_check import PINS, RELEASE, SEED, sphere

SITES = (3, 1, 18)
HELD = (3, 0, 4, 7, 5)
I2 = np.eye(2)
I5 = np.eye(5)
T = np.array([[1, 1j], [1j, 1]]) / (1 + 1j)
LEFT = np.diag([1, 0])
TOL = 1e-10


def wiring(mounted):
    g, *_ = sphere(1, mounted)
    assert all(g.has_edge(i, j) for route in (SITES, HELD) for i, j in pairwise(route))
    return dict(
        release=RELEASE,
        level=1,
        seed=SEED,
        manifest_sha256=PINS[1][0],
        archive_sha256=PINS[1][1],
        pivot=list(SITES),
        reference=list(HELD),
    )


def circuit(mobile, middle, side):
    """Compose three charged whole swaps on the exchange arm only."""
    labels = [mobile, middle, 0] if side == 0 else [0, middle, mobile]
    flux = [-side * CHARGE_THIRDS[mobile]] * 2
    for j in (1, 0, 1):
        out = swap_term(labels[j], labels[j + 1], flux[j])
        labels[j : j + 2] = out.left, out.right
        flux[j] = out.flux
    return labels, flux


def arrival(middle):
    step = np.zeros((10, 10), complex)
    for side in range(2):
        for tag in range(1, 6):
            labels, flux = circuit(tag, middle, side)
            assert (
                labels[1] == middle
                and labels[side * 2] == 0
                and labels[2 - side * 2] == tag
            )
            assert flux == [-(1 - side) * CHARGE_THIRDS[tag]] * 2
            col = side * 5 + tag - 1
            step[col, col] = 1 / (1 + 1j)
            step[(1 - side) * 5 + tag - 1, col] = 1j / (1 + 1j)
    return step


def span(rows):
    """SVD over the real space of Hermitian matrices, checking rank separation."""
    n = rows.shape[-1]
    data = rows.reshape(-1, n * n)
    _, sv, vt = np.linalg.svd(
        np.column_stack([data.real, data.imag]), full_matrices=False
    )
    assert not np.any((sv > 1e-10) & (sv < 1e-6))
    rank = sum(sv > TOL)
    v = vt[:rank]
    return (v[:, : n * n] + 1j * v[:, n * n :]).reshape(rank, n, n)


def close(rows):
    """Repeated brackets of generators with their growing span."""
    original = span(rows)
    basis = original
    sizes = [len(basis)]
    while True:
        a, b = original[:, None], basis[None, :]
        crossed = (1j * (a @ b - b @ a)).reshape(-1, *basis.shape[1:])
        more = span(np.concatenate((basis, crossed)))
        if len(more) == len(basis):
            return sizes
        assert len(basis) < len(more) <= 51
        sizes.append(len(more))
        basis = more


def directions(counts, common=False, colour=False):
    ports = booked_generators()
    if colour:
        ports = ports[:, :3, :3] - np.eye(3)[None, :, :] / 3
    rows = []
    for n in counts:
        walk = np.linalg.matrix_power(T, n)
        addr = walk.conj().T @ (I2 if common else LEFT) @ walk
        rows.extend(np.kron(addr, h) for h in ports)
    return np.array(rows)


def witness(n, common):
    """Return probability at L after two ties with a single positive port pulse."""
    h = booked_generators()[0][:3, :3]
    colour = np.linalg.eigh(h)[1][:, -1]
    np.testing.assert_allclose(h @ colour, colour, atol=1e-13)
    launch = np.r_[colour, 0, 0, np.zeros(5)]
    gate = pulse(0, pi / 6)
    insertion = (
        np.kron(I2, gate) if common else np.kron(LEFT, gate) + np.kron(I2 - LEFT, I5)
    )
    step = arrival(4)
    answer = (
        np.linalg.matrix_power(step, 2 - n)
        @ insertion
        @ np.linalg.matrix_power(step, n)
        @ launch
    )
    return float(np.linalg.norm(answer[:5]) ** 2)


def report(mounted=False):
    ports = booked_generators()
    t = arrival(4)
    for m in range(1, 6):
        np.testing.assert_array_equal(arrival(m), np.kron(T, I5))
    permutations = set()
    count = 0
    for perm, _, u in lifts():
        permutations.add(perm)
        count += 1
        np.testing.assert_allclose(
            u @ ports @ u.conj().T, ports[list(perm)], atol=1e-12, rtol=0
        )
        chart = np.kron(I2, u)
        np.testing.assert_allclose(chart @ t, t @ chart, atol=1e-13, rtol=0)
    return dict(
        source=wiring(mounted),
        proper_maps=len(permutations),
        signed_lifts=count,
        common_all_counts=close(directions(range(4), common=True)),
        left_zero=close(directions([0])),
        left_zero_two=close(directions([0, 2])),
        left_zero_one=close(directions([0, 1])),
        left_all_counts=close(directions(range(4))),
        colour_left_zero_one=close(directions([0, 1], colour=True)),
        left_return=dict(
            common=[round(witness(n, True), 12) for n in range(3)],
            addressed=[round(witness(n, False), 12) for n in range(3)],
        ),
    )


if __name__ == "__main__":
    args = argparse.ArgumentParser(description=__doc__)
    args.add_argument("--mounted", action="store_true")
    result = report(args.parse_args().mounted)
    Path(__file__).with_name("result.json").write_text(
        json.dumps(result, indent=2) + "\n"
    )
