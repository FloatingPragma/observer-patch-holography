"""Audit of the enrolled contacts, symmetry exclusions and the actual counters."""
from fractions import Fraction as F
from itertools import combinations

import numpy as np
import pytest
from scipy.linalg import expm

from model.candidate_laws.reciprocal_seam.openwave.row_02.dressed_charge import orbital_passage as p


@pytest.fixture(scope="module")
def result():
    return p.run()


@pytest.mark.parametrize("matched", (False, True))
def test_every_signed_write(matched):
    sites, edges, _, charges = p.o.layout()
    field = p.field(matched)
    assert [sum((int(i == x)-int(i == y))*v for (x, y), v in zip(edges, field, strict=True))
            for i in range(len(sites))] == list(charges)
    # List the path of a negative load from A to every possible site.
    paths = [()]*12+[(0,)]*12+[(1,), (0, 2), (3,), (0, 4)]
    history = np.array([[3*int(k in path) for k in range(5)] for path in paths])
    initial = []
    for a, _, b, _ in p.GATES:
        x, y = sites.index(a), sites.index(b)
        initial.append(field[edges.index(tuple(sorted((x, y))))]*(1 if x < y else -1))
    assert tuple(sum((e+int(d))**2-e**2 for e, d in zip(initial, change, strict=True))/36
                 for change in history) == p.prices(matched)
    for k, (x, y) in enumerate(p.BRIDGES):
        for i, j in p.PAIR:
            for stock in (p.o.L, p.o.D):
                word = {i: stock, j: p.o.U}
                writes = history[i].copy()
                term = p.o.swap_term(word.get(x, 0), word.get(y, 0), int(writes[k]))
                writes[k] = term.flux
                dest = {x: y, y: x}.get(i, i)
                assert np.array_equal(writes, history[dest])
                assert term.amplitude == 1
    if matched:
        assert p.prices(True)[25] == p.prices(True)[27] == -F(5, 56)
    else:
        assert p.prices() == (0,)*12+(F(3, 28),)*12+(-F(1, 84), F(23, 56), F(13, 84), F(9, 56))


@pytest.mark.parametrize(("bridges", "matched", "order", "rank"),
                         [(1, False, 5, 0), (3, False, 2, 4), (5, True, 2, 4)])
def test_barrier_for_all_waits(bridges, matched, order, rank):
    rotations = p.ob.marker.geometry()[1][::2]
    opposite = p.ob.chamber()[2]
    if order == 5:
        r = next(r for r in rotations if r[10] == 10 and r[3] != 3)
    else:
        r, = [opposite[g] for g in rotations
              if opposite[g[10]] == 10 and opposite[g[3]] == (1 if matched else 3)]
    ports = np.arange(28)
    ports[12:24] = 12+r
    if matched:
        ports[25], ports[27] = 27, 25
    perm = p.INDEX[tuple(ports[p.PAIR].T)]
    h = p.generator(bridges, matched)
    assert (h[perm][:, perm] != h).nnz == 0
    assert np.array_equal(p.both(0)[perm], p.both(0))
    proj = p.ob.chamber()[1]
    total = np.zeros_like(proj)
    moved = proj
    for _ in range(order):
        total += moved
        moved = moved[p.ob.lift(r)]
    assert np.array_equal(moved, proj)
    assert np.array_equal(total@total, 60*order*total)
    assert np.trace(total) == 60*order*rank
    if rank == 0:
        with pytest.raises(ValueError, match="No resolved arrivals"):
            p.certificate(np.random.default_rng(42), p.joint(1939, bridges=1))


def test_independent_laplacian_and_forward_exponential():
    adjacency = np.zeros((28, 28), dtype=int)
    for offset in (0, 12):
        adjacency[offset:offset+12, offset:offset+12] = p.ob.marker.geometry()[0]
    for x, y in p.BRIDGES:
        adjacency[x, y] = adjacency[y, x] = 1
    h = np.zeros((756, 756))
    prices = p.prices()
    for k, (i, j) in enumerate(p.PAIR):
        for x in np.flatnonzero(adjacency[i]):
            h[p.INDEX[x, i if x == j else j], k] = -.5
        for y in np.flatnonzero(adjacency[j]):
            if y != i:
                h[p.INDEX[i, y], k] = -.5
        h[k, k] = float(prices[i])-h[:, k].sum()
    assert np.array_equal(h, p.generator().toarray())
    u = expm((-1939j/2048)*h)
    for _ in range(11):
        u = u@u
    z = ((p.both(0).T@u)@p.both(1)).ravel()
    assert np.linalg.norm(np.outer(z, z.conj())/8-p.joint(1939)) < 1e-10


def test_tomography_with_complex_correlations():
    pairs = [tuple(sorted(pair)) for group, phase in p.bases() if phase == 1 for pair in group]
    assert sorted(pairs) == list(combinations(range(8), 2))
    rng = np.random.default_rng(104)
    z = rng.normal(size=(8, 8))+1j*rng.normal(size=(8, 8))
    rho = z@z.conj().T/np.linalg.norm(z)**2
    assert np.max(abs(p.decode(p.record(rng, rho))-rho)) < 2*p.RADIUS
    for dim in (1, 7, 8):
        v = (np.eye(8)[:, :dim]@np.eye(8)[:dim]).ravel()
        reading = p.certificate(rng, .1*np.outer(v, v)/dim)
        assert bool(reading["bound"] > 1) == (dim == 8)
    mixed = p.certificate(rng, np.eye(64)/640)
    assert mixed["bound"] < 1


def test_launch_and_arrival_banks(result):
    for i in (0, 1):
        q = p.both(i)
        assert np.linalg.norm(q.T@q-np.eye(8)) < 1e-12
    record = result[1939]["arrival"]
    assert abs(record["chance"]-.00442518) < p.RADIUS
    assert abs(record["mismatch"]-.049404) < 2*p.RADIUS
    assert record["bound"] > 1.00016
    for t in (1024, 1938, 1939, 1940):
        data = result[t]["arrival"]
        assert len(data["reference"]) == 15
        assert all(len(k) == 8 and sum(k) == p.N for k in data["reference"])
        assert len(data["failures"]) == 18
        assert data["launches"] == sum(data["failures"])+19*p.N
        assert 162 < data["source_rejections"]/data["launches"] < 164
        assert p.witness(data["swap"], data["reference"])["bound"] > 1
    controls = result["controls"]
    for k in ("matched", "two", "marked"):
        assert controls[k]["chance"] > .002
        assert controls[k]["bound"] <= 1
    assert controls["half"]["bound"] > 1
    assert controls["half"]["mismatch"] > .09


def test_work_from_all_contacts(result):
    h = p.generator()
    for t in (1024, 1938, 1939, 1940):
        for sign, row in zip((-1, 1), result[t]["work"], strict=True):
            initial = p.doorway(1, sign)
            mid = p.fly(t/2, initial)
            def full(v):
                return np.vdot(v, h@v).real/4
            assert abs(full(mid)-full(initial)) < 1e-10
            assert abs(row["activation"]-.25) < 1e-13
            work = sum(full(mid*np.exp(1j*a*p.CUT[:, None])) for a in (-np.pi/3, np.pi/3))/2
            assert abs(work-full(mid)-row["work"]) < 2*p.RADIUS
            assert sign*row["work"] > .007


def test_full_rank_except_at_isolated_waits():
    # A nonzero Taylor coefficient of det(L^T exp(z * 504 H) R) over Q.
    # Work exactly modulo 1009, which divides none of 0!, ..., 92!.
    prime, degree = 1009, 92
    h2, projector, _ = p.ob.chamber()

    def columns(which, x):
        a = projector@p.ob.insert(x, p.ob.reference(x))
        return p.lift(which, np.hstack((a, h2@a-10*a))).astype(np.int64)

    left, right = columns(0, 8).T, columns(1, 10)
    scaled = [504*x for x in p.prices()]
    assert all(v.denominator == 1 for v in scaled)
    diagonal = np.array(scaled, dtype=np.int64)[p.PAIR[:, 0], None]
    swaps = [p.swap(*e) for e in p.CENTRE+p.BRIDGES]
    coeff = []
    for n in range(degree+1):
        coeff.append(left@right % prime)
        step = diagonal*right+252*sum(right-right[s] for s in swaps)
        right = (step % prime)*pow(n+1, -1, prime) % prime
    entries = np.array(coeff).transpose(1, 2, 0)
    # Laplace expansion over the last row of each column subset.
    det = {(): np.array([1]+[0]*degree, dtype=np.int64)}
    for k in range(1, 9):
        for cols in combinations(range(8), k):
            total = sum((-1)**(k-1+j)*np.convolve(det[cols[:j]+cols[j+1:]], entries[k-1, col])
                        for j, col in enumerate(cols))
            det[cols] = total[:degree+1] % prime
    assert det[tuple(range(8))][degree] == 431
