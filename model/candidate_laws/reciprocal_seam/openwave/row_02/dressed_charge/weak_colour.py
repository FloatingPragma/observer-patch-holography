"""An inserted negative single on a colour singlet, using the full quiet delivery."""

from fractions import Fraction
from functools import cache
from hashlib import sha256
from itertools import combinations
import json
from math import pi, sqrt
from pathlib import Path

import numpy as np
from scipy import sparse
import sympy as sp

from . import weak_angular as angular, weak_moment as moment, weak_survey as survey
from ..enclosure.transport.transfer.relay import measure as relay

OUT = Path(__file__).with_suffix(".json")
SEED = 79044661258231
GATE = 0
TRIPLES = np.array(list(combinations(range(12), 3)))
WORDS = np.array([(*t, i) for t in TRIPLES for i in range(12) if i not in t])
KEY = 12**np.arange(4)
INDEX = np.full(12**4, -1)
INDEX[WORDS @ KEY] = np.arange(len(WORDS))


def delivery():
    """Run the inverse quiet route with only the gateway port exposed at A."""
    q = relay.q
    stored = json.loads(q.OUT.read_bytes())
    original = json.loads(relay.OUT.read_bytes())
    assert original["source_sha256"] == sha256(q.OUT.read_bytes()).hexdigest()
    assert original["manifest_sha256"] == q.rings.MANIFEST
    links, owners, d, faces, _ = q.cut.chart()
    base = q.sharp(stored["owners"])
    assert [r[0] for r in stored["owners"]] == owners
    park = tuple(links.index(tuple(e)) for e in original["park"])
    work = {}
    for name in ("00", "10", "01", "11"):
        prepared, _ = q.prepare(base, links, *map(int, name))
        zero, finish, _ = q.cut.source.stroke(prepared, links, park)
        assert not any(zero)
        forward, start, _ = q.stroke(finish, links, q.MOVES)
        shift, arrived, tag = q.stroke(start, links, q.MOVES[::-1])
        assert (start[664], start[691], arrived[664], tag[664]) == (0, 5, 5, 691)
        assert arrived == finish and shift == -forward
        p = sp.Matrix([-q.POTENTIAL.get(i, 0) for i in owners])
        assert shift == d.T*p and not any(faces.T*shift)
        charges = sp.Matrix([q.Q[start[i]] for i in owners])
        cost = (shift.dot(shift)+2*p.dot(charges))/36
        assert cost == -sp.Rational(original["panels"][name]["vacancy"]["work"])
        work[name] = str(cost)
    return dict(**{k: original[k] for k in ("release", "run", "manifest_sha256", "footprint")},
                relay_sha256=sha256(relay.OUT.read_bytes()).hexdigest(), work=work)


def action(p):
    """Sort the three colour positions and retain their alternating sign."""
    image = p[WORDS]
    flips = sum((image[:, i] > image[:, j]).astype(int) for i, j in combinations(range(3), 2))
    image[:, :3].sort(axis=1)
    return INDEX[image @ KEY], 1-2*(flips % 2)


def exchange(i, j):
    p = np.arange(12)
    p[i], p[j] = j, i
    return action(p)


def matrix(step):
    dest, sign = step
    return sparse.csr_matrix((sign, (np.arange(len(dest)), dest)), shape=(len(dest),)*2)


@cache
def chamber():
    group, sub = angular.actions()
    k = sum(sparse.eye(len(WORDS), dtype=int)-matrix(exchange(*edge))
            for edge in angular.CELL_SEAMS)
    g = sum(matrix(action(p)) for p in group)
    s = sum(matrix(action(p)) for p in sub).tocsr()
    assert np.all(s.diagonal() == 1) and np.all(s.indptr[1:] % 12 == 0)
    rows = np.flatnonzero(s.indices[s.indptr[:-1]] == np.arange(len(WORDS)))
    lift = s[:, rows]
    h = ((k+g)[rows] @ lift).toarray()
    assert h.shape == (165, 165) and np.array_equal(h.T, h)
    assert ((k+g) @ lift != lift @ sparse.csr_matrix(h)).nnz == 0
    return k, lift, h


def certificate():
    """Two simple lowest four-dimensional levels from an integer matrix."""
    h = chamber()[2]
    p = sp.Matrix(h).charpoly().as_poly()
    t = p.gen
    q = p.exquo(sp.Poly((t-11)**2-5, t))
    tail = q.exquo(sp.Poly(t-10, t))
    # Count positive roots of tail(10-x) by its one sign change.
    signs = [int(sp.sign(a))*(-1)**i for i, a in enumerate(tail.shift(10).all_coeffs())]
    assert signs == [1]*161 + [-1]*2
    assert q.eval(sp.Rational(9951567, 10**6)) < 0 < q.eval(sp.Rational(9951568, 10**6))
    return dict(dimension=len(h), first="(11-sqrt(5))/2",
                second=["9951567/2000000", "9951568/2000000"], third="5")


def injection(port=GATE):
    # Ground wedge of one uniform and two slow one-port modes. The double
    # is uniform on the nine remaining slots. Eight choices survive insertion.
    adjacency = angular.w.ob.marker.geometry()[0]
    _, u = np.linalg.eigh(adjacency)
    blank = np.stack([np.linalg.det(u[:, [i, j, 11]][TRIPLES])
                      for i, j in combinations(range(8, 11), 2)], axis=1)
    source = np.repeat(blank, 9, axis=0)*(WORDS[:, 3, None] == port)*sqrt(8/9)
    assert abs(np.sum(source**2)/3 - 2/3) < 1e-13
    return source


def uniform(columns):
    """Forget the placement of L coherently, allowing D to move as well."""
    a = columns.reshape(220, 9, -1)
    return np.repeat(a.mean(axis=1), 9, axis=0)


@cache
def detector():
    """Four-type spectrum. Average over the sixty launches related by proper turns."""
    k, lift, h = chamber()
    e, v = np.linalg.eigh(h)
    valid = e < 60-1e-8
    # The unshifted price is bounded by 30. Check the rotation sum on each side.
    basis = (lift @ v[:, valid])/sqrt(12)
    twice = e[valid]
    np.testing.assert_allclose(k @ basis, basis*twice, atol=1e-11, rtol=0)
    np.testing.assert_allclose(k @ (lift @ v[:, ~valid]),
                               (lift @ v[:, ~valid])*(e[~valid]-60), atol=1e-11, rtol=0)
    source = injection()/sqrt(2)
    channels = [uniform(source), source-uniform(source)]
    # For each four-type copy, a single tetrahedral invariant has one
    # quarter of the rotationally averaged weight. The input is normalized
    # conditional on a vacant port. Keep other rotations in the refusal bin.
    weights = np.zeros((len(twice), 2))
    for p in angular.actions()[0]:
        dest, sign = action(p)
        for column, entry in enumerate(channels):
            projected = basis.T @ (sign[:, None]*entry[dest])
            weights[:, column] += np.sum(projected**2, axis=1)/15
    return twice/2, weights, basis


@cache
def line_basis(line):
    """Recover the four independent columns of one simple line."""
    k = chamber()[0]
    energies, _, columns = detector()
    v = columns[:, line]
    orbit = []
    for p in angular.actions()[0]:
        dest, signs = action(p)
        orbit.append(v[dest]*signs)
    basis, s, _ = np.linalg.svd(np.stack(orbit, axis=1), full_matrices=False)
    assert s[3] > 1 and s[4] < 1e-10
    basis = basis[:, :4]
    np.testing.assert_allclose(k @ basis, 2*energies[line]*basis, atol=1e-11, rtol=0)
    return basis


def signed_probe(basis, charge):
    """Sum the thirty marked exchange returns in each of four bearing charts."""
    op = np.zeros((4, 4, 4))
    for (i, j), row in zip(moment.cur.EDGES, moment.rows().T/sqrt(30), strict=True):
        dest, sign = exchange(i, j)
        word = (charge[:, i]-charge[:, j])*sign
        op += row[:, None, None]*(basis.T @ (word[:, None]*basis[dest]))
    return op


def angular_probes(line):
    """Project the same signed current probe for L alone and for all negatives."""
    basis = line_basis(line)
    placement = np.linalg.norm(uniform(basis))**2/4
    a = WORDS[:, 3, None] == np.arange(12)
    colour = np.any(WORDS[:, :3, None] == np.arange(12), axis=1)
    # Sandwich by the uniform placement of D on the eight other slots.
    negative = a + (~(a | colour))/8
    results = {}
    for name, charge in (("lower", a.astype(float)), ("negative", negative)):
        op = signed_probe(basis, charge)
        gram = moment.rows()[:3] @ moment.rows()[:3].T
        rates = np.sum(op*op, axis=(1, 2))/4
        for i, x in enumerate(op):
            np.testing.assert_allclose(x.T @ x, rates[i]*np.eye(4), atol=1e-13, rtol=0)
            for j in range(3):
                y = op[j]
                if i < 3:
                    expected = -2*rates[0]*gram[i, j]
                    np.testing.assert_allclose(x@y+y@x, expected*np.eye(4), atol=1e-13, rtol=0)
                else:
                    np.testing.assert_allclose(x@y, y@x, atol=1e-13, rtol=0)
        results[name] = [round(float(rates[i]), 12) for i in (0, 3)]
    return dict(uniform_lower=round(float(placement), 12), probe_rates=results)


def pointer(phase):
    return survey.kernel(phase*survey.N/(2*pi))


def standard(rng, phase):
    bank = rng.multinomial(survey.TRIALS, pointer(phase))
    centre, bounds, _ = survey.peak(bank, survey.TRIALS, single=True)
    return dict(centre=centre, height=int(bank[centre])), bounds


def scan(rng, field, gain, width):
    """Survey both placement flags, with no price cut in the scanner."""
    frequencies, weights, _ = detector()
    table = np.zeros((survey.N, 2))
    skip = weights.sum(axis=1) < 1e-14
    assert weights[skip].sum() < 1e-12
    # Use the same frequency and weight grid before drawing on both platforms.
    # The worst accumulated phase error about the aperture centre is <8.2e-8.
    shifts = (frequencies.round(11)-(5-sqrt(5)))*survey.STEP*gain + float(field)/3
    weights = weights.round(11)
    for theta, row in zip(shifts[~skip], weights[~skip], strict=True):
        assert 0 < theta < 2*pi
        table += pointer(theta)[:, None]*row
    n = int(rng.binomial(survey.TRIALS, 2/3))
    outcomes = rng.multinomial(n, np.r_[table.ravel(), 1-table.sum()])
    counts = outcomes[:-1].reshape(-1, 2)
    ref, (low, high) = standard(rng, float(field)/3)
    records = []
    for j in range(2):
        peak, (a, b), floor = survey.peak(counts[:, j], n)
        assert 0 < a-high < b-low
        records.append(dict(bin=peak, height=int(counts[peak, j]),
                            floor=round(floor, 10),
                            price=[round((a-high)/width[1], 8), round((b-low)/width[0], 8)]))
    return dict(field=str(field), gain=gain, rejected=survey.TRIALS-n,
                other=int(outcomes[-1]), totals=counts.sum(axis=0).tolist(),
                reference=ref, peaks=records)


def run():
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    source = delivery()
    rng = np.random.default_rng(SEED)
    zero, x = standard(rng, 0)
    dimer, y = standard(rng, survey.STEP)
    width = y[0]-x[1], y[1]-x[0]
    readings = [scan(rng, Fraction(source["work"][name]), gain, width)
                for name, gain in (("00", 1), ("11", 1), ("11", .5))]
    return dict(source=source, certificate=certificate(), seed=SEED, trials=survey.TRIALS,
                bins=survey.N, zero=zero, dimer=dimer, settings=readings,
                low=angular_probes(0), next_line=angular_probes(1),
                scope="Internal work of an insertion relative to a colour singlet on replicas.",
                electron_mass=None)


if __name__ == "__main__":
    print(json.dumps(run(), indent=2))
