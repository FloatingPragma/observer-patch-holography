"""Replay each whole swap with real seam records, then test the ideal joint detector.

Only the booked compiler, released chart, launch data and tree convention are
shared. No drive.py operator, bound or intermediate result is imported.
"""

from fractions import Fraction
from hashlib import sha256
from itertools import pairwise, product
import json
from pathlib import Path

import networkx as nx
import numpy as np
import pytest

from model.candidate_laws.reciprocal_seam.openwave.row_04.quantum_flight import launch
from model.candidate_laws.reciprocal_seam.openwave.row_13.coherent_exit import support
from model.candidate_laws.reciprocal_seam.openwave.row_13.gradient_release.cycles import (
    plan,
)
from model.candidate_laws.reciprocal_seam.openwave.row_13.uniform_release.measure import (
    opening_tree,
)

HERE = Path(__file__).resolve().parent


def read(path):
    return json.loads((HERE / path).read_bytes())


@pytest.fixture(scope="module")
def setup():
    data, g = support.source()
    f, _ = launch.complete()
    edges = sorted(g.edges)
    order = [f.edges.index(k) for k in edges]
    C = f.c[order].astype(int)
    D = np.array([[int(i == u) - int(i == v) for u, v in edges] for i in range(80)])
    steady = np.linalg.pinv(D).T
    write = f.write[:, order].T
    paths = np.zeros((80, len(edges)), dtype=int)
    tree = opening_tree(g)
    for i in range(80):
        for u, v in pairwise(nx.shortest_path(tree, i, 0)):
            paths[i, edges.index(tuple(sorted((u, v))))] = 1 if u < v else -1
    assert np.all((paths @ D.T)[:, 1:] == np.eye(80)[:, 1:])
    # Release from the two tagged lower stocks, including the pre-delivery
    # pulses, the tree currents and the eleven post-delivery slots.
    pre = read("../gradient_release/impulses.json")
    initial = np.zeros(80)
    initial[[0, 9]] = -3
    initial[[3, 16, 7, 8, 6, 11]] = 1
    baseline = -(initial @ paths @ write) * f.phase**10
    for k, coeff in enumerate(pre["impulses"]):
        baseline -= (initial[pre["sites"]] @ coeff @ C.T @ write) * f.phase ** (10 + k)

    def returned(book, sites):
        a = (paths @ write) * f.phase**10
        for k, v in enumerate(book["post"]):
            a[book[sites]] += (np.asarray(v) @ C.T @ write) * f.phase ** (10 - k)
        return a

    prepared = returned(read("../uniform_release/word.json"), "addresses")
    detector = returned(read("../common_motion/drives.json"), "sites")
    return (
        data,
        g,
        f,
        edges,
        order,
        C,
        D,
        steady,
        write,
        paths,
        baseline,
        prepared,
        detector,
    )


def words(g, edges, start, end, kicks, bare):
    """Expand the actual circuits without collapsing repeated laps."""

    def compile_at(positions):
        _, _, _, stages = plan(g, edges, kicks, 13, positions)
        return [
            b"".join(p + laps * times + p[::-1] for p, laps, times in stage)
            for stage in stages
        ]

    before = compile_at(start)
    after = compile_at(end)
    after[0] = bytes(bare) + after[0]
    return [before[lag] for lag in range(6, 0, -1)] + after


def simulate_swaps(seams, slot, holders, stock):
    left = np.empty(len(slot), int)
    right = np.empty(len(slot), int)
    for k, e in enumerate(slot):
        i, j = seams[e]
        left[k], right[k] = holders[i], holders[j]
        holders[i], holders[j] = holders[j], holders[i]
    return stock[right] - stock[left]


def energy(E, B, C, area):
    return ((E * E).sum(axis=1) + (B**2) @ area - ((E @ C) * B).sum(axis=1) / 3) / 18


def every_price(E, B, C, area, seams, kicks):
    # Complete the square at each seam. B is fixed within a booking slot.
    # Re-evaluate the changed square on every occurrence of that seam.
    initial = energy(E, B, C, area)
    shift = B @ C.T / 6
    delta = np.zeros(kicks.shape, float)
    for i in np.unique(seams):
        ix = np.flatnonzero(seams == i)
        start = E[:, i] - shift[:, i]
        offsets = np.cumsum(kicks[ix], axis=0)
        field = start + offsets
        delta[ix] = np.diff(field**2, axis=0, prepend=(start**2)[None, :])
        E[:, i] += offsets[-1]
    prices = initial + np.cumsum(delta, axis=0) / 18
    np.testing.assert_allclose(prices[-1], energy(E, B, C, area), atol=2e-8, rtol=0)
    return prices


def real_modes(f, order, z):
    position = z.real * np.sqrt(36 / f.nu)
    momentum = z.imag * np.sqrt(36 * f.nu) + f.k * position / 6
    return position @ f.u[order].T, (momentum @ f.v.T) / np.sqrt(f.area)


def joint(f, terminal, post, words, detector, plain, n):
    ids = np.array(list(product(range(3), repeat=4)))
    x, y = np.where(np.count_nonzero(ids[:, None] != ids, axis=2) == 1)
    assert len(x) == 648 and np.all(np.count_nonzero(words[x] != words[y], axis=1) == 2)
    idle = terminal * f.phase ** (10 + n)

    def loss(changes):
        shifted = idle[x] + (post[y] - post[x]) @ changes
        diff = shifted - idle[y]
        return -np.expm1(-0.5 * (abs(diff) ** 2).sum(axis=1)).sum() / 81

    assert loss(plain) > 1e-3
    return loss(detector)


@pytest.mark.parametrize(
    "family,form", product(["neutral", "positive"], ["together", "apart"])
)
def test_drive(setup, family, form):
    (
        data,
        g,
        f,
        edges,
        order,
        C,
        D,
        steady,
        write,
        paths,
        baseline,
        prepared,
        detector,
    ) = setup
    previous = read("../common_motion/result.json")[family]
    start = previous["start"]
    end = previous[form]["end"]
    bare = previous[form]["bare_swaps"]
    spec = data[family]
    q = np.array([row["q"] for row in spec["rows"]])
    assert start == spec["sites"] and len(q) == 81
    assert np.array_equal(q, list(support.sharp_words(int(family == "positive"))))
    row = read("result.json")[family][form]
    pre = q @ np.eye(80, dtype=int)[start]
    post = q @ np.eye(80, dtype=int)[end]
    opening = baseline + pre @ prepared
    current = read("pulses.json")
    columns = [current["sites"].index([a, b]) for a, b in zip(start, end, strict=True)]
    kicks = np.array(current["post"])[:, columns] @ C.T
    assert not np.any(kicks @ D.T)
    slots = words(g, edges, start, end, kicks, bare)
    assert len(slots) == 13
    holders = list(range(80))
    E, B = real_modes(f, order, opening)
    E += pre @ steady
    release = float(Fraction(spec["release"]))
    np.testing.assert_allclose(
        energy(E, B, C, f.area).mean(), release, atol=1e-12, rtol=0
    )
    peaks = []
    radiated = np.zeros_like(opening)
    delivery = post @ paths - pre @ paths
    for k, slot in enumerate(slots):
        seams = np.frombuffer(slot, np.uint8)
        delta = simulate_swaps(edges, slot, holders, pre.T)
        pulse = q @ kicks[abs(k - 6)] + (delivery if k == 6 else 0)
        actual = np.zeros_like(pulse)
        np.add.at(actual.T, seams, delta)
        np.testing.assert_array_equal(actual, pulse)
        assert [holders[i] for i in (start if k < 6 else end)] == start
        prices = every_price(E, B, C, f.area, seams, delta)
        peaks.append((prices.max(), prices.mean(axis=1).max()))
        # The reported nominal maximizer is a witness to the rounded lower
        # endpoint. A nonzero inherited field need not maximize there.
        i, j, stage = row["sharp"]["at"]
        if k == stage:
            assert prices[i - 1, j] >= row["sharp"]["lower"]
        i, stage = row["mean"]["at"]
        if k == stage:
            assert prices[i - 1].mean() >= row["mean"]["lower"]
        np.testing.assert_allclose(
            E @ D.T, (pre if k < 6 else post), rtol=0, atol=1e-10
        )
        radiated += pulse @ write * f.phase ** (12 - k)
        if k < 12:
            B -= (E @ C) / f.area / 3
            E += B @ C.T / 3
    peak = np.max(peaks, axis=0)
    final = opening * f.phase**12 + radiated
    ee, bb = real_modes(f, order, final)
    np.testing.assert_allclose(ee + post @ steady, E, rtol=0, atol=3e-11)
    np.testing.assert_allclose(bb, B, rtol=0, atol=3e-11)
    steady_final = ((post @ steady) ** 2).sum(axis=1) / 18
    plain = paths @ write * f.phase**10

    def price(z):
        return (steady_final + (abs(z) ** 2) @ (2 * f.nu)).mean()

    runs = []
    for before, after in [(0, 0), (1, 13), (67, 150), (1024, 383)]:
        terminal = opening * f.phase ** (before + 12) + radiated
        # Remove all the circulation pulses, keeping the booked bare transfer.
        control = opening * f.phase ** (before + 12) + delivery @ write * f.phase**6
        assert price(control) > release + 1 / 150
        assert (price(terminal) < release + 1 / 150) == (form == "together")
        loss = joint(f, terminal, post, q, detector, plain, after)
        assert 0 < loss < 1e-6
        runs.append((price(terminal), loss))

    # Independent triangle bounds for arbitrary waits before and after the
    # drive. Each angle preserves the norms, including on the idle branch.
    def norm(z):
        return np.linalg.norm(z, axis=1)

    def root_energy(z):
        return norm(z * np.sqrt(2 * f.nu))

    work_bound = (
        steady_final + (root_energy(opening) + root_energy(radiated)) ** 2
    ).mean()
    x, y = np.where(np.count_nonzero(q[:, None] != q, axis=2) == 2)
    assert len(x) == 648
    envelope = (
        norm(opening[x] - opening[y])
        + norm(radiated[x] - radiated[y])
        + norm((post[y] - post[x]) @ detector)
    )
    loss_bound = envelope @ envelope / 162
    assert loss_bound <= row["ideal_deficit_upper"] / 10**12
    assert work_bound <= row["released_upper"] / 10**12
    assert (work_bound - release <= 1 / 150) == (form == "together")
    assert row["bookings"] == sum(map(len, slots))
    assert row["sharp"]["upper"] < 17000
    assert row["steps"] == list(map(len, slots))
    assert row["programme_sha256"] == sha256(b"\xff".join(slots)).hexdigest()
    for value, key in zip(peak, ("sharp", "mean"), strict=True):
        assert row[key]["lower"] <= value <= row[key]["upper"]
    for work, loss in runs:
        assert work <= work_bound
        assert loss <= loss_bound
