"""Exact aperture calculations and direct comparisons on all 660 charged words."""

from math import sqrt

import numpy as np

from model.candidate_laws.reciprocal_seam.openwave.row_02.dressed_charge import weak_exchange as e

w = e.w


def test_charts_loading_and_removal():
    offsets, a, b = e.booking()
    assert offsets == [1553752664, 1553752688, 1553752667]
    adj, chart, _ = w.ob.marker.geometry()
    u = e.blank(b)
    np.testing.assert_allclose(adj@u, -u, atol=1e-14)
    # Construct the matrix elements directly by removing either lower.
    bare = np.zeros((660, 12))
    for row, (i, j, k) in enumerate(w.WORDS):
        bare[row, j] = (u[k]-u[i])/sqrt(24)
        bare[row, k] = (u[j]-u[i])/sqrt(24)
    np.testing.assert_allclose(np.sum(bare[:, adj[b] == 1]**2, axis=0), .9)
    for mouth in (a, b):
        raw, routes = e.insertion(mouth, u)
        np.testing.assert_array_equal(chart[::2][routes, np.arange(12)], np.full(12, mouth))
        np.testing.assert_allclose(raw, bare, atol=1e-14)
    for label in (0, 4, 5):
        for other in (0, 4, 5):
            out = e.GATE.route.swap_term(label, other, 3)
            assert (out.left, out.right) == (other, label)
            # To match the weak inventories A must gain L without losing U.
            if (label, other) == (0, 5):
                assert out.flux == 0


def test_integer_loading_gram():
    adj, chart, _ = w.ob.marker.geometry()
    h, _, z = w.chamber()
    opposite = w.ob.chamber()[2]
    shift = np.roll(np.eye(5, dtype=int), 1, axis=0)
    b = shift+shift.T-shift@shift-shift.T@shift.T
    gram = 10*np.eye(5, dtype=int)-2
    incidence = np.zeros((12, 66), dtype=int)
    for k, (i, j) in enumerate(w.PAIRS):
        incidence[[i, j], k] = 1
    for parity in (1, -1):
        c = e.projector(parity)
        dc = h@c-10*c
        assert np.array_equal(c@c, 30*c) and np.trace(c) == 240
        assert not np.any(incidence@c) and np.trace(dc) == 0
        assert np.array_equal(z.T@z@c, 66*c)
        assert np.array_equal(h@dc-10*dc, (2 if parity == 1 else 10)*c)
        for x in range(12):
            y = np.flatnonzero(adj[x])[0]
            p = next(p for p in chart if p[x] == x and adj[y, p[y]])
            sites = [y]
            for _ in range(4):
                sites.append(p[sites[-1]])
            j = np.zeros((66, 12), dtype=int)
            for i in sites:
                j[w.PAIRS.index(tuple(sorted((x, i)))), i] = 1
                j[w.PAIRS.index(tuple(sorted((x, opposite[i])))), i] = parity
                j[:, opposite[i]] = parity*j[:, i]
            u = np.full(12, -1)
            u[[x, opposite[x]]] = 5
            raw = np.zeros((660, 12), dtype=int)
            for row, (i, r, s) in enumerate(w.WORDS):
                raw[row, r], raw[row, s] = u[s]-u[i], u[r]-u[i]
            assert np.array_equal(c@z.T@raw, 198*c@j)
            j = j[:, sites]
            assert np.array_equal(j.T@c@j, gram)
            assert np.array_equal(j.T@dc@j, gram if parity == 1 else -14*b)


def test_odd_trace_for_every_energy_three_blank():
    # Construct a basis of all antipodally even, zero-sum single-port amplitudes.
    adj = w.ob.marker.geometry()[0]
    opposite = w.ob.chamber()[2]
    axes = np.flatnonzero(opposite > np.arange(12))
    pairs = (np.eye(12, dtype=int)+np.eye(12, dtype=int)[opposite])[:, axes]
    u = pairs[:, 1:]-pairs[:, :1]
    contract = np.zeros((5, 12, 66), dtype=int)
    for k, (i, j) in enumerate(w.PAIRS):
        contract[:, i, k], contract[:, j, k] = u[j], u[i]
    h, c, z = w.chamber()
    dc = h@c-10*c
    for mode, r in zip(u.T, contract, strict=True):
        raw = np.zeros((660, 12), dtype=int)
        for row, (i, j, k) in enumerate(w.WORDS):
            raw[row, j], raw[row, k] = mode[k]-mode[i], mode[j]-mode[i]
        assert np.array_equal(c@z.T@raw, 33*c@r.T)
        assert np.array_equal(r[opposite]@c, -r@c)
    for matrix, multiplier, neighbourhood in ((c, 48, 0), (dc, 0, -336)):
        right = contract@matrix
        for left, factor in ((contract, multiplier), (adj@contract, neighbourhood)):
            values = np.einsum("aij,bij->ab", left, right)
            assert np.array_equal(values, factor*(u.T@u))


def test_every_equal_weight_subset_and_changed_store():
    _, a, x = e.booking()
    u = e.blank(x)
    src, _ = e.insertion(a, u)
    sites = np.flatnonzero(w.ob.marker.geometry()[0][x])
    for s in (-1, 1):
        line = e.line(src, 1, s)
        scale = 11/80*(1+s/sqrt(2))
        controls = line[:, sites]@e.directions()/sqrt(scale/2)
        np.testing.assert_allclose(controls.T@controls, np.eye(4), atol=1e-12)
        # Exact scalar conditions on each subset are checked by the simplex identity.
        reduced = controls.T@line/sqrt(scale/2)
        weights = np.array([np.outer(v, v) for v in reduced.T]).reshape(12, 16)
        mask = np.array([[(n >> j) & 1 for j in range(12)] for n in range(1, 4096)])
        arrays = (mask@weights).reshape(-1, 4, 4)
        gain = np.trace(arrays, axis1=1, axis2=2)/4
        error = np.linalg.norm(arrays-gain[:, None, None]*np.eye(4), axis=(1, 2))
        counts = np.bincount(mask[(error < 1e-12) & (gain > 1e-12)].sum(axis=1))
        assert counts.tolist() == [0]*5+[32, 64, 32, 0, 0, 1, 2, 1]
        altered, _ = e.insertion(a, w.ob.reference(x)[:, 0]/2)
        singular = np.linalg.svd(e.line(altered, 1, s), compute_uv=False)
        assert singular[0] > 1.5*singular[3]


def test_odd_gain_in_every_active_direction():
    _, a, x = e.booking()
    src, _ = e.insertion(a, e.blank(x))
    sites = np.flatnonzero(w.ob.marker.geometry()[0][x])
    opposite = w.ob.chamber()[2]
    for s in (-1, 1):
        y = e.line(src, -1, s)
        np.testing.assert_allclose(y[:, opposite], -y, atol=1e-14)
        np.testing.assert_allclose(y[:, x], 0, atol=1e-14)
        p, values, _ = np.linalg.svd(y[:, sites], full_matrices=False)
        for start, rel in ((0, 1), (2, -1)):
            gain = 11/80*(1+rel*7/(5*sqrt(2)))
            basis = p[:, start:start+2]
            np.testing.assert_allclose(values[start:start+2]**2, gain/2, atol=1e-14)
            share = np.sum(abs(basis.T@y[:, sites])**2, axis=0)
            np.testing.assert_allclose(share, gain/5, atol=1e-14)
            for ports, divisor in ((sites, 10), (range(12), 12)):
                path, = e.transfer(y, y, ports)
                np.testing.assert_allclose(path@basis, gain/divisor*basis, atol=1e-14)


def test_fidelity_and_failure_counts():
    result = e.run()
    gains = [11/800*(1+s*7/(5*sqrt(2))) for s in (-1, 1) for _ in range(2)]
    for key, row in result["even"].items():
        np.testing.assert_allclose(result["odd"][key], gains, atol=1e-14)
        scale = 11/80*(1+int(key)/sqrt(2))
        assert abs(row["load"]-scale/10) < 1e-13
        for setting, data in row["settings"].items():
            if setting in ("twelve", "five"):
                denominator = 12 if setting == "twelve" else 10
                assert abs(data["transfer"]-(scale/denominator)**2) < 1e-14
                assert abs(data["complete"]-.5*scale/10*(scale/denominator)**2) < 1e-14
                assert data["fidelity_floor"] > .984
            elif setting == "marked":
                assert data["fidelity_floor"] < .12
            elif setting == "dephased":
                assert data["fidelity_floor"] < .25
            else:
                assert .8 < data["fidelity_floor"] < .85
            for bank in data["banks"]:
                assert 0 < bank["arrived"] < bank["ready"] < bank["vacant"] < bank["upper"] < e.SHOTS
                assert np.sum(bank["counts"]) == bank["arrived"]
                if setting in ("marked", "dephased"):
                    assert bank["agreement"] < .71
