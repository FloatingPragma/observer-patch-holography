"""Audit the full charged word law and an algebraic transfer minor."""

from itertools import permutations
from math import sqrt

import numpy as np
from scipy.sparse import diags

from model.candidate_laws.reciprocal_seam.openwave.row_02.dressed_charge import weak_live as l

f = l.f


def test_signed_writes_and_mirror():
    f.verify_links()
    assert any(np.array_equal(p, l.ROTATION) for p in f.w.ob.marker.geometry()[1][::2])
    q = np.r_[l.ROTATION+12, l.ROTATION, 25, 24, 27, 26, 29, 28]
    reverse = f.INDEX[tuple(q[f.WORDS].T)]
    assert np.array_equal(reverse[l.SRC], l.DST)
    k = f.generator()
    assert (k[reverse][:, reverse] != k).nnz == 0
    for n, b in ((1, 0), (2, 0), (2, 3), (2, -3)):
        rate, source = l.launch(n)
        assert abs(rate-(1+1/sqrt(5))/48*11/192*(1+7*sqrt(2)/10)/8/30) < 1e-17
        np.testing.assert_allclose(source, f.source()[1], atol=1e-14)
        live = l.fields(n, b)
        prices = l.electric(n, b)
        assert np.array_equal(prices[reverse], l.electric(n, -b))
        assert np.max(prices) <= 3
        assert np.all(live[l.SRC, 0] == -1.5*n-b)
        assert np.all(live[l.DST, 0] == 1.5*n-b)
        positions = f.WORDS[:, 1:] if n == 2 else f.WORDS[:, :1]
        # Reconstruct each owner's signed balance independently, with the
        # return circulation and the parked donors and colour triples.
        ab, ah, bc, az, by = live.T
        ret = 1.5 if n == 1 else 0
        divergence = np.column_stack((ab+ah+az, -ab+bc+by, -ah, -bc, -az+ret, -by-ret))
        inventories = np.column_stack([np.isin(positions, cell).sum(axis=1)
                                       for cell in f.CELLS])
        h_colours = 3*(3-n)
        colours = [0, 0, h_colours, 0, 3-b, 3*(n-1)+b]
        assert 2+3+h_colours <= 12 and min(colours) >= 0 and max(colours) <= 6
        inventories[:, 2] += 3-n
        assert np.array_equal(divergence, colours-3*inventories)
        for j, (a, c) in enumerate(f.p.BRIDGES):
            expected = live.copy()
            for left, right in ((0, 0), (0, 5), (5, 0), (5, 5)):
                where = ((positions == a).any(axis=1) == bool(left)) & (
                    (positions == c).any(axis=1) == bool(right))
                expected[where, j] += f.threshold.meter.swap_term(left, right).flux
            assert np.array_equal(live[f.swap(a, c)], expected)


def test_full_rank_algebraic_witness():
    prime, s5, s10 = 1009, 244, 162
    assert (s5**2 % prime, s10**2 % prime) == (5, 10)
    h, c, z = f.w.chamber()
    m = (z@(10*c+s10*(10*c-h@c))) % prime
    adj = f.w.ob.marker.geometry()[0]
    unit = np.eye(12, dtype=np.int64)
    u = (5*unit+s5*adj)@(unit-unit[f.w.ob.chamber()[2]])@(unit[2]-unit[8])
    sr = np.array([int(j == 0)*(u[k]-u[i])+int(k == 0)*(u[j]-u[i])
                   for i, j, k in f.w.WORDS])
    v = np.column_stack([m[:, [0, 1, 3, 4]], m@z.T@sr]) % prime
    for n, b, residue in ((2, 0, 836), (2, -3, 793), (2, 3, 793), (1, 0, 600)):
        scaled = 16*(f.generator()+diags(l.electric(n, b)))
        h16 = scaled.astype(np.int64)
        assert (scaled != h16).nnz == 0
        a = np.zeros((len(f.WORDS), 5), dtype=np.int64)
        a[l.SRC] = v
        cols = []
        for order in range(53):
            cols.append(v.T@a[l.DST] % prime)
            a = ((h16@a) % prime*pow(order+1, -1, prime)) % prime
        cols = np.array(cols)
        d = np.zeros(53, dtype=np.int64)
        for perm in permutations(range(4)):
            sign = (-1)**sum(x > y for i, x in enumerate(perm) for y in perm[i+1:])
            term = [sign]
            for i, j in enumerate(perm):
                term = np.convolve(term, cols[:, i, j])[:53] % prime
            d += term
        assert d[52] % prime == residue
        assert cols[11, 4, 4] == 462


def test_terminal_records():
    result = l.run()
    for name, n, b, target in (("lower", 2, 0, .002093965121898),
                                ("partner", 1, 0, .000754483608361),
                                ("plus", 2, 3, .000046624262649),
                                ("minus", 2, -3, .000046624262649)):
        record = result[name]
        assert sum(record["terminal"]) == l.TRIALS
        assert record["exact"][0] < target < record["exact"][1]
        v = l.flight(n, b)
        start = f.lift(0, l.launch(n)[1])
        h = f.generator()+diags(l.electric(n, b))
        assert abs(np.linalg.norm(v)-1) < 2e-11
        assert abs(np.vdot(v, h@v)-start@(h@start)) < 2e-10
        assert abs(abs(l.launch(n)[1]@v[l.DST])**2-target) < 1e-12
        for bank in record["energies"].values():
            assert sum(bank["field"]) == bank["shots"]
    assert sum(result["one_bridge"]["terminal"][1:4]) == 0
    assert result["one_bridge"]["charge"][0] > .06
    assert result["parked"]["angular"][1] < result["lower"]["angular"][0]
    assert result["minus"]["centre"][1] < result["plus"]["centre"][0]
