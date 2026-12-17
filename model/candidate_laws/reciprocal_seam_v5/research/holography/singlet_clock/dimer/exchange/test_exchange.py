"""Check both signs by transporting a distinguishable tag under the whole generator."""

import json

import networkx as nx
import numpy as np
import pytest
from scipy.sparse import csr_matrix, diags, eye
from scipy.sparse.linalg import expm_multiply

from ... import replay
from ...charge import release as law
from . import clocks, detector, junction, release


def tagged(sector, label):
    """Two copies per word, indexed by which occurrence carries the audit tag."""
    size = len(sector.words)
    identity = eye(2*size, format="csr")
    cost = diags(np.tile(sector.electric, 2))
    positions = [junction.at(w, label) for w in sector.words]
    for layer in sector.layers:
        h = cost.copy()
        for e in layer:
            a, b = sector.edges[e]
            dest = []
            for sheet in range(2):
                for i, w in enumerate(sector.words):
                    j = sector.swaps[e, i]
                    tag = positions[i][sheet]
                    if w[a] != w[b]:
                        tag = {a: b, b: a}.get(tag, tag)
                    dest.append(j + size*positions[j].index(tag))
            assert np.array_equal(np.array(dest)[dest], np.arange(2*size))
            swap = csr_matrix((np.ones(2*size), (dest, np.arange(2*size))), shape=identity.shape)
            h = h+law.RATE*(identity-swap)
        yield -1j*h


@pytest.mark.parametrize("k", [2, 3])
def test_registration(k):
    j = junction.selection(k)
    s = j.sector(True)
    pairs = list(junction.pairing(s, k))
    arcs = list(junction.transport(s, pairs))
    expected = {2: (64, 18, 210, 72, 552, 12), 3: (144, 57, 1260, 168, 1396, 20)}
    assert (j.candidates, j.spanning, len(pairs), sum(map(bool, pairs)),
            sum(map(len, arcs)), junction.first_overlap(arcs)) == expected[k]
    # Match the boundary convention against the oriented tree cuts.
    graph = nx.DiGraph(j.edges)
    for e, (_, child) in enumerate(j.edges):
        side = nx.descendants(graph, child) | {child}
        n = np.sum(np.array(s.words)[:, sorted(side)] == 5, axis=1)
        assert np.array_equal(np.array(s.fluxes)[:, e], j.field[e]+3*(n-n[0]))


@pytest.mark.parametrize("k", [2, 3])
@pytest.mark.parametrize("deposited", [True, False])
def test_tag(k, deposited):
    s = junction.selection(k).sector(deposited)
    stop, _ = release.STOPS[k]
    pairs = list(junction.pairing(s, k))
    keep = np.array(list(map(bool, pairs)))
    native = tuple(release.gates(s))
    plus = np.array(list(release.evolve(s, native, stop, keep)))
    signs = np.array([-1 if p and p[0][1] > p[1][1] else 1 for p in pairs])
    free_signs = {}
    for label in (5, 0):
        minus = tuple(release.gates(s, label))
        free_signs[label] = release.unguarded(s, k, minus, keep)[0]
        for u, v in zip(native, minus, strict=True):
            for op in (u, v):
                assert np.max(abs((op.conj().T @ op-eye(len(pairs))).data), initial=0) < 3e-13
            assert np.max(abs((abs(u)-abs(v)).data), initial=0) < 1e-14
        direct = np.array(list(release.evolve(s, minus, stop, keep)))
        if label == 5:
            charge_order = direct
        else:
            np.testing.assert_allclose(direct, charge_order*signs*signs[0], rtol=0, atol=2e-13)
        generators = tuple(tagged(s, label))
        x = np.r_[s.launch(), np.zeros(len(keep), complex)]
        for t in range(stop):
            x = expm_multiply(generators[t % len(generators)], x)
            x[~np.tile(keep, 2)] = 0
            front, back = np.split(x, 2)
            np.testing.assert_allclose(front+back, plus[t], rtol=0, atol=2e-13)
            np.testing.assert_allclose(front-back, direct[t], rtol=0, atol=2e-13)
    # Without the guard there is no corresponding gauge equivalence.
    assert abs(free_signs[0]-free_signs[5]) > 1e-5
    assert release.unguarded(s, k, native, keep)[1] < .33
    # The free control has no partner guard. Evolve the law's unmodified whole generator.
    gens = [-1j*csr_matrix(s._generator(layer)) for layer in s.layers]
    x = s.launch()
    for t, v in enumerate(release.evolve(s, native, stop, np.ones_like(keep))):
        x = expm_multiply(gens[t % len(gens)], x)
        np.testing.assert_allclose(x, v, rtol=0, atol=2e-13)


def test_counts():
    data = detector.experiment()
    assert json.loads(json.dumps(data)) == json.loads(
        (replay.HERE / "dimer/exchange/records.json").read_bytes())
    for row in data["runs"]:
        k, deposited, n = row["junction"]["length"], row["deposited"], row["copies"]
        pred = release.comparison(k, deposited)
        for name, answers in row["counts"].items():
            allowed = detector.compatible(answers, n, pred)
            assert name in allowed
            if name in ("release", "reversed"):
                assert len(set(allowed) & {"release", "reversed"}) == 1
                assert ("parity" in allowed) == (k == 3 and not deposited)
        assert detector.compatible(row["counts"]["free"], n, pred) == ["free"]


def test_clocks():
    for k in (2, 3):
        for mark in (0, 5):
            ref = clocks.calibration(k, mark)
            assert clocks.separation(k, mark) > .0189 > 2*clocks.ERROR
            for f in (0, 1):
                reports = clocks.rates(k, mark, f, collider=True)
                np.testing.assert_allclose(ref[f], reports, atol=2e-12, rtol=0)
            contrast = abs(ref[0]-ref[1]).max(axis=-1)
            if mark == 0:
                assert contrast.max() < 1e-12
            else:
                assert contrast[:3].max() < 1e-12
                assert .000601 < contrast[3] < .000603 < clocks.ERROR
    data = clocks.simulate()
    clocks.audit(data)
    assert data == json.loads((replay.HERE / "dimer/exchange/dates.json").read_bytes())
