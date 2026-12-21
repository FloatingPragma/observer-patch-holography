"""Packet controls, independent source/eligibility checks and statistical inversion."""

import json
from itertools import product
import numpy as np
import pytest

from ..compass import late, second
from ..reading_check import check_readings
from . import settings, read


def reverse(info, all_loads):
    """Trace from every target neighbour backwards through the tied contacts."""
    ballot = info["ballots"]
    links = info["neighbors"]
    # Opposite traversal to forward prediction. Initial single-single
    # appointments have a common score, so only their ballots matter.
    edges = sorted(
        ((i, j) for i, u in enumerate(links) for j in u if j > i),
        key=lambda z: tuple(sorted([ballot[i] for i in z], reverse=True)),
    )
    result = []
    for t, loads in enumerate(all_loads, settings.FIRST):
        roots = set(np.flatnonzero(loads != 1).tolist())
        candidates = {a for a in roots if not roots.intersection(links[a])}
        reverse_reach = [set() for _ in links]
        for h in candidates:
            for v in links[h]:
                reverse_reach[v].add(h)
        for i, j in edges:
            if i not in roots and j not in roots:
                reverse_reach[i] = reverse_reach[j] = (
                    reverse_reach[i] | reverse_reach[j]
                )
        for source in roots:
            for peer in links[source]:
                candidates -= reverse_reach[peer] - {source}
        result.extend((t, h, int(loads[h]) - 1) for h in sorted(candidates))
    return np.asarray(result)


@pytest.mark.parametrize(
    "key,naive,bad", zip(settings.packet.keys(), [6931, 2186, 7475], [53, 63, 49])
)
def test_foreign_arrival_guard_and_first_transfer(key, naive, bad):
    info, _ = settings.archive.inputs(key)
    words, peers, _, _ = settings.packet.read(key)
    initial = words[settings.FIRST :, :, 0] // 27
    expected = reverse(info, initial)
    rows, _, data = read.read(key)
    np.testing.assert_array_equal(data["rows"], expected)
    # A receiver can also identify the first transfer by literal local codes.
    t, h, q, ans = rows[:, :4].T
    for first, code, charge in zip(ans, words[t, h], q, strict=True):
        stay, send = (70, 68) if charge > 0 else (10, 12)
        assert np.all(code[:first] == stay)
        if first < 3:
            assert code[first] == send
    # Nearest-neighbour isolation alone fails on actual histories.
    u, a = np.where(initial != 1)
    clean = (initial[u[:, None], np.asarray(info["neighbors"])[a]] == 1).all(1)
    code = words[u[clean] + settings.FIRST, a[clean]]
    change = code // 27 != code // 3 % 3
    before = np.c_[
        np.ones(len(code), bool), ~np.logical_or.accumulate(change[:, :2], axis=1)
    ]
    assert len(code) == naive
    assert np.sum(np.any(before & (code // 9 % 3 != 1), axis=1)) == bad


def archived_axes(key, info, pairs, g, load):
    """Recover the dipole basis from load changes alone, before reading meters."""
    path = late.ROOT / (key + ".npz")
    assert settings.archive.digest(path) == json.loads(
        (late.ROOT / "hashes.json").read_bytes()
    )["reports"][path.name]
    with np.load(path) as saved:
        signal = saved["signal"]

    # Invert the edge differences on zero-mean functions. The constant
    # mode has no effect because each transfer conserves total load.
    n = len(info["faces"])
    lap = 3 * np.eye(n)
    lap[np.arange(n)[:, None], info["neighbors"]] = -1
    divergence = np.zeros((n, 3))
    a, b = pairs.T
    np.add.at(divergence, a, g)
    np.add.at(divergence, b, -g)
    potential = np.linalg.solve(lap + 1 / n, divergence)
    np.testing.assert_allclose(potential[a] - potential[b], g, atol=1e-10, rtol=0)

    # A degenerate eigenspace can change by one orthogonal matrix. All
    # recorded displacements must agree under that same change of basis.
    x = (load.astype(float) - info["initial_loads"]) @ potential
    left, strength, right = np.linalg.svd(x.T @ signal)
    assert strength[-1] > 1e-6
    axes = left @ right
    np.testing.assert_allclose(x @ axes, signal, atol=1e-9, rtol=0)
    return g @ axes


@pytest.mark.parametrize("key", settings.packet.keys())
def test_projection_from_archived_equal_load_meters(key):
    data = settings.load(key)
    info, _ = settings.archive.inputs(key)
    pairs, g = settings.gradient(info, False)
    words, _, _, address = settings.packet.read(key)
    load = words[settings.FIRST - 1 : -1, :, -1] // 3 % 3
    g = archived_axes(key, info, pairs, g, load)
    mask = load[:, pairs[:, 0]] == load[:, pairs[:, 1]]
    gram = np.einsum("se,ei,ej->sij", mask, g, g, optimize=True)
    val, basis = np.linalg.eigh(gram)
    inverse = (basis / np.sqrt(val[:, None, :])) @ basis.transpose(0, 2, 1)
    path = second.ROOT / (key + ".npz")
    assert (
        settings.archive.digest(path)
        == json.loads((second.ROOT / "hashes.json").read_bytes())["files"][key]
    )
    with np.load(path) as source:
        z = np.einsum("ti,tij->tj", source["first"], inverse)
    predicted = z @ g.T
    t, h, q = data["rows"].T
    neighbors = np.asarray(info["neighbors"])
    peers = neighbors[h]
    edges = address[peers[:, :, None], neighbors[peers]]
    u = predicted[(t - settings.FIRST)[:, None, None], edges]
    energy = np.sum(u * u, axis=2) * len(neighbors) / 24
    np.testing.assert_allclose(energy, data["source"], atol=1e-9, rtol=0)
    assert np.diff(np.sort(energy), axis=1).min() > 1e-7
    assert not np.any(mask[(t - settings.FIRST)[:, None], address[h[:, None], peers]])
    # Reversing charge at fixed readings reverses contact ranks while
    # preserving which actual neighbours have largest/smallest fitted cost.
    dest, hi, lo = read.forecasts(data, neighbors)
    flipped = dict(data, rows=data["rows"] * np.array([1, 1, -1]))
    reverse, high, low = read.forecasts(flipped, neighbors)
    np.testing.assert_array_equal(dest, reverse[:, ::-1])
    np.testing.assert_array_equal(high, 2 - hi)
    np.testing.assert_array_equal(low, 2 - lo)


def test_fair_offers_and_likelihood():
    first = [
        next((j for j, ok in enumerate(row) if ok), 3)
        for row in product([0, 1], repeat=3)
    ]
    np.testing.assert_array_equal(np.bincount(first) / 8, read.PROB)
    for alt in read.RIVALS.values():
        np.testing.assert_allclose(alt @ (read.PROB / alt), 1)
    allrows = np.concatenate([read.read(k)[0] for k in settings.packet.keys()])
    summary = read.measure(allrows)
    check_readings(summary, json.loads((settings.HERE / "results.json").read_bytes())["joint"])
    _, _, _, ans, high, low = allrows.T
    weight = read.PROB[high] / read.PROB[low]
    p = weight / (1 + weight)
    for multiplier in summary["odds"]:
        rival = multiplier * weight / (1 + multiplier * weight)
        lr = np.where(
            ans == high, p / rival, np.where(ans == low, (1 - p) / (1 - rival), 1)
        )
        np.testing.assert_allclose(np.log(lr).sum(), read.LIMIT, rtol=0, atol=1e-8)
        np.testing.assert_allclose(
            rival * (p / rival) + (1 - rival) * (1 - p) / (1 - rival), 1
        )
