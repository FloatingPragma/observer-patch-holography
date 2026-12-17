"""Native sector controls and an interval proof of late home-frequency separation."""

from copy import deepcopy
from itertools import permutations
from math import pi, sqrt

import numpy as np
import pytest
from flint import acb_mat, acb_poly, arb, ctx
from scipy.linalg import expm

from ... import dynamics
from . import field_release as world


def _sectors(c):
    # Rebuild the eligible contacts from the slots and local names.
    keys = c["keys"]
    offers = sorted(
        (slot, name, peer)
        for i, name in enumerate(keys)
        for slot, peer in zip(c["slots"][i], c["peers"][i], strict=True)
        if slot and peer in keys and name < peer
    )
    edges = [(i, j) for _, i, j in offers]
    for tag_label in range(1, 6):
        if dynamics.Q[tag_label] != c["tag_charge"]:
            continue
        bg = 4 if c["bg"] == 0 else 5
        labels = dict.fromkeys(keys, bg)
        labels[c["tag"]] = tag_label
        sector = dynamics.Sector(edges, labels, [0] * len(edges))
        # One native word and its forced links at each World position.
        positions = [
            keys.index(sector.owners[row.index(tag_label)]) for row in sector.words
        ]
        assert sorted(positions) == list(range(len(keys)))
        yield sector, np.argsort(positions)


def _peers(case):
    h, _, layers = world.layout(case)
    return [i + j - h for layer in layers for i, j in layer if h in (i, j)]


def test_all_colours_links_and_stops():
    count = 0
    for case in world.cases():
        tag, first, layers = world.layout(case)
        assert first == _peers(case)[0]
        assert np.array_equal(
            world.launch(case, 0), world.launch(case, 0, partner=first)
        )
        for sector, rows in _sectors(case):
            count += 1
            assert rows[tag] == 0
            native = []
            for step, gate, edges in zip(
                sector.layers, world.gates(case), layers, strict=True
            ):
                registered = tuple(
                    tuple(case["keys"].index(y) for y in sector.edges[j]) for j in step
                )
                assert edges == registered
                u = expm(-1j * sector._generator(step))
                np.testing.assert_allclose(
                    u[np.ix_(rows, rows)], gate, atol=1e-14, rtol=0
                )
                native.append(u)
            for peer in _peers(case):
                # The alternative is an actual link-dressed reciprocal exchange column.
                key = case["keys"][peer]
                j = next(
                    i
                    for i, e in enumerate(sector.edges)
                    if set(e) == {key, case["tag"]}
                )
                assert sector.swaps[j, 0] == rows[peer]
                link = np.zeros(len(sector.edges))
                link[j] = (case["tag_charge"] - case["bg"]) * (
                    1 if sector.edges[j][0] == key else -1
                )
                np.testing.assert_array_equal(sector.fluxes[rows[peer]], link)
                for phase in (None, 0, pi / 2, -pi / 2, 1.7):
                    v = sector.launch()
                    if phase is not None:
                        v = (2 * v + np.exp(1j * phase) * v[sector.swaps[j]]) / sqrt(5)
                    for copied in (False, True):
                        p = world.readings(case, phase, partner=peer, copied=copied)
                        assert p.shape == (25, len(rows))
                        # Keep amplitudes through the first turn in both arms.
                        x = v.copy()
                        native_rows = [abs(x[rows]) ** 2]
                        for n in range(24):
                            for k, u in enumerate(native):
                                if not copied or (n, k) == (0, 0):
                                    x = u @ x
                                    if copied:
                                        x = abs(x) ** 2
                                else:
                                    x = abs(u) ** 2 @ x
                            native_rows.append(x[rows] if copied else abs(x[rows]) ** 2)
                        np.testing.assert_allclose(native_rows, p, atol=2e-13, rtol=0)
    assert count == 32


def test_record_and_sign_controls():
    for c in world.cases():
        tag, _, _ = world.layout(c)
        free = world.readings(c)
        marked = world.readings(c, copied=True)
        np.testing.assert_allclose(free[1], marked[1], atol=1e-14, rtol=0)
        assert marked[2, tag] - free[2, tag] > 0.045
        assert max(abs(free[2] - marked[2])) > 0.245
        with pytest.raises(ValueError, match="neighbor"):
            world.readings(c, 0, partner=tag)
    # If the first layer already reaches the partner, a copied location
    # after that turn retains the phase-dependent first outcome.
    c = world.cases()[1]
    plus = world.readings(c, pi / 2, copied=True)
    minus = world.readings(c, -pi / 2, copied=True)
    assert np.max(abs(plus[1] - minus[1])) > 0.79
    changed = deepcopy(c)
    changed["E"][1][2] = 1
    with pytest.raises(ValueError, match="blank"):
        world.gates(changed)


def _sweeps(case):
    sector, rows = next(_sectors(case))
    size = len(rows)
    eye = acb_mat(np.eye(size, dtype=int).tolist())
    u = d = eye
    for layer in sector.layers:
        # Construct exact Hamiltonians from native integral links and permutations.
        h = acb_mat(size, size)
        for col, r in enumerate(rows):
            h[col, col] = arb(sum(e**2 for e in sector.fluxes[r])) / 108
            for edge in layer:
                moved = rows.tolist().index(sector.swaps[edge, r])
                if moved != col:
                    h[col, col] += arb.pi() / 4
                    h[moved, col] -= arb.pi() / 4
        g = (-1j * h).exp()
        u = g * u
        d = acb_mat([[abs(x) ** 2 for x in row] for row in g.tolist()]) * d
    return u, d


def _isolated_mode(case):
    u, d = _sweeps(case)
    z, left, right = u.eig(left=True, right=True)
    h, _, _ = world.layout(case)
    pairs = list(permutations(range(len(z)), 2))
    ratios = [z[i] / z[j] for i, j in pairs]
    for peer in _peers(case):
        found = False
        for k, (i, j) in enumerate(pairs):
            polynomial = d.charpoly()
            for b, t in enumerate(ratios):
                if b != k:
                    polynomial *= acb_poly([-t, 1])
            assert polynomial.degree() == len(z) ** 2 - 1
            gain = abs(polynomial(ratios[k])) / sum(map(abs, polynomial.coeffs()))
            sharp = phased = gain
            for a in (i, j):
                s = abs(right[h, a] * left[a, h])
                b = abs(right[h, a] * left[a, peer])
                sharp *= s
                phased *= abs(2 * s - b) / arb(5).sqrt()
            floor = arb("0.020") if len(z) == 3 else arb("0.0128")
            if sharp > floor and phased > floor:
                found = True
                break
        assert found


def test_every_late_window_every_phase():
    with ctx.workprec(192):
        for case in world.cases():
            _isolated_mode(case)
