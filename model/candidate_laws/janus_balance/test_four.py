"""Cross-check the four-home generator against the mixture, switches and full books."""

from itertools import product
import json
from math import atanh, cos, log, pi, sin, sqrt
from pathlib import Path

from flint import arb, ctx
import numpy as np
import pytest

from ..janus import network
from . import four, four_replay, four_trial, menu, odds


SIGNS = (-1, 1)
G = 1/sqrt(5)
S = (1+G)/2
U, V = sqrt(S), sqrt(1-S)
H = atanh(G)
ALPHA = 2*pi/5
I = np.eye(2)
X = np.array([[0, 1], [1, 0]])
Y = np.array([[0, -1j], [1j, 0]])
Z = np.diag([1, -1])


def tensor(a, b, c, d):
    return np.kron(np.kron(a, b), np.kron(c, d))


def state(x=0, y=0, z=0):
    return (I+x*X+y*Y+z*Z)/2


def mixture(left, middle, right, tied):
    # End axes use their own frame with port 0 on Z. Sum the actual
    # positive native preparations and the two unreported signs.
    prob, first, second, corr, other = map(float, four.probabilities())
    result = np.zeros((16, 16), dtype=complex)
    for u, v, inner, i, j, flip in product(SIGNS, repeat=6):
        for xy in (True, False):
            p, q = (first, corr) if xy else (second, other)
            weight = (prob if xy else 1-prob)/8
            weight *= p if i == 1 else 1-p
            weight *= (i == j) if tied else (p if j == 1 else 1-p)
            weight *= q if flip == 1 else 1-q
            a, b = left*u, right*v
            if xy:
                x = state(a*i*V, inner*U, 0)
                y = state(b*j*V, middle*inner*flip*U, 0)
            else:
                x = state(a*i*U, 0, a*inner*V)
                y = state(b*j*U, 0, b*middle*inner*flip*V)
            result += weight*tensor(state(z=u), x, y, state(z=v))
    return result


def centred_log(rho):
    w, basis = np.linalg.eigh(rho)
    assert min(w) > 0
    return (basis*(np.log(w)-np.log(w).mean())) @ basis.conj().T


def moved(logarithm, k, winding=0):
    values, basis = np.linalg.eigh(logarithm)
    unitary = (basis*np.exp(-1j*values*k*(ALPHA+2*pi*winding)/(2*H))) @ basis.conj().T
    return unitary @ tensor(G*Z+2*G*X, I, I, I) @ unitary.conj().T


def probe_matrix(kind, k, sign):
    # Reconstruct a spin question from all six implemented contrasts.
    contrasts = four.Probe(kind, k, sign).vector()
    terms = []
    for p, score in zip(menu.AXES, contrasts, strict=True):
        if kind == "end":
            ring = network.frames.R[0]
            if p == 0:
                x, y, z = 0, 0, 1
            else:
                d = 1 if p in ring else -1
                angle = ALPHA*ring.index(p if d > 0 else network.opp[p])
                x, y, z = d*2*G*cos(angle), d*2*G*sin(angle), d*G
        else:
            x, y, z = map(float, four.coordinates(p))
        terms.append(float(score)*(x*X+y*Y+z*Z))
    return sum(terms)/2


def device(left, middle, right, k):
    result = np.zeros((16, 16), dtype=complex)
    for lam, beta, chi in product(SIGNS, repeat=3):
        far = probe_matrix("far", k, right*lam)
        near = probe_matrix("near", k, middle*beta)
        end = probe_matrix("end", k, left*chi)
        result += tensor(end, (I+chi*near)/2, (I+beta*far)/2, (I+lam*Z)/2)
    return result


def close(a, b):
    assert np.max(np.abs(a-b)) < 1e-12


def test_generator():
    with ctx.workprec(192):
        for left, middle, right in product(SIGNS, repeat=3):
            a = left*tensor(Z, X, I, I)
            b = middle*tensor(I, Y, Y, I)
            c = right*tensor(I, I, X, Z)
            quiet = mixture(left, middle, right, False)
            tied = mixture(left, middle, right, True)
            close(np.trace(quiet), 1)
            h = centred_log(quiet)
            close(h, H*(sqrt(3)*(a+c)/2+b))
            close(np.linalg.eigvalsh(h), H*np.repeat([-2, -1, 1, 2], 4))
            # The entire difference is traceless at each site.
            ac = a @ c
            close(tied-quiet, (2*S*(1-S)-coefficient_d())*ac/16)
            assert abs(np.trace(centred_log(tied) @ ac)/16) > .1
            for k in (1, 2):
                change = moved(h, k)
                close(change, device(left, middle, right, k))
                close(change, moved(h, k, 2))
                odd = moved(h, k, 1)
                if k == 1:
                    close(change+odd, 2*G*tensor(Z, I, I, I))
                else:
                    close(change, odd)


def test_native_switches():
    with ctx.workprec(192):
        vertices = np.array([[float(a) for a in four.coordinates(i)] for i in network.ports])
        for p, q in product(network.ports, repeat=2):
            close(vertices[p] @ vertices[q], float(odds.real(menu.dot(p, q))))
        for x, y in zip(four.probabilities(), four_replay.probabilities(), strict=True):
            assert (x-y).contains(0) and abs(x-y) < 1e-40
        choices = list(product(("far", "near", "end"), (1, 2), SIGNS))
        choices.extend((key, 0, 1) for key in "XYZ")
        for spec in choices:
            table = four.Probe(*spec)
            cuts, sides = four_replay.distribution(spec)
            starts = [arb(0)]+cuts+[arb(1)]
            for p in network.ports:
                result = arb(0)
                for k, u in enumerate(menu.AXES):
                    mass = starts[k+1]-starts[k]
                    assert mass > 0
                    result += mass*(2*sides[int(network.side(p, u) < 0)][k]-1)
                actual = table.vector()[menu.AXES.index(min(p, network.opp[p]))]
                delta = actual-result if p in menu.AXES else actual+result
                assert delta.contains(0) and abs(delta) < 1e-40
    with pytest.raises(ValueError, match="Unknown preparation"):
        four.settle(0, 1, 0, "cut")
    with pytest.raises(ValueError, match="Unsupported"):
        four.paths(2)


def coefficient_d():
    return (3-sqrt(5))/(3+sqrt(5))

def quiet_means(axis, tied):
    norm = 3+sqrt(5)
    a = sqrt(15)/(2*norm)
    b = (sqrt(5)/2+1)/norm
    d = 2*S*(1-S) if tied else coefficient_d()
    e = (sqrt(5)/2-1)/norm
    return (0, 0, 0, 0, a*(axis == "X"), a*(axis == "X"), b*(axis == "Y"),
            d*(axis == "X"), -e*(axis == "Z"))


def probe_means(k, cut):
    c = cos(k*ALPHA/2)
    s = sin(k*ALPHA/2)
    a, d, e = c**3, sqrt(3)*c*s*s, s**3
    f = sqrt(d*d+e*e)
    j = sqrt(1-a*a)
    scale = (1-G*G)*sin(ALPHA)
    remote = 0 if cut else -scale*S*e
    return (G, (V*d+cut*U*e)/f, (not cut)*U*e/f, 0, -U*f/j,
            G*G+(1-G*G)*cos(ALPHA)*a, scale*j, remote, remote*G)


def interval(cell):
    minus, plus = cell
    m = (plus-minus)/(plus+minus)
    radius = sqrt(2*log(7560)/(plus+minus))
    return m-radius, m+radius


def data():
    return json.loads(Path(__file__).with_name("four.json").read_text(encoding="utf-8"))


@pytest.mark.parametrize("index", range(len(four_trial.BLOCKS)))
def test_books(index):
    row = data()[index]
    level, arm = four_trial.BLOCKS[index]
    assert row == four_trial.collect(level, arm)
    assert row["paths"] == (18 if level else 5)
    total = row["paths"]*row["size"]
    for axis in "XYZ":
        for cell, target in zip(row[axis], quiet_means(axis, arm == "tied"), strict=True):
            assert sum(cell)*3 == total
            low, high = interval(cell)
            assert low < target < high
    if not level:
        assert row["fresh"] == []
        return
    targets = probe_means(1, arm == "cut")+probe_means(2, arm == "cut")
    for cell, target in zip(row["fresh"], targets, strict=True):
        assert sum(cell) == total
        low, high = interval(cell)
        assert low < target < high


def test_extra_term_from_counts():
    # A necessary condition for a log with no AC term is d = a*c+b*e.
    # Retain unequal outside coefficients. Use only the observed intervals.
    row = data()[3]
    assert row["arm"] == "tied"
    a, c, b, d, neg_e = map(interval, (row["X"][4], row["X"][5], row["Y"][6],
                                        row["X"][7], row["Z"][8]))
    upper = max(x*y for x in a for y in c)-min(x*y for x in b for y in neg_e)
    assert d[0]-upper > .007


def sector_score(tied, k):
    """Signed remote response of the reference itself at the specified interval."""
    with ctx.workprec(160):
        g = 1/arb(5).sqrt()
        h, alpha = g.atanh(), 2*arb.pi()/5
        t = k*alpha/(2*h)
        norm = (2*h).cosh()+h.cosh()
        a = arb(3).sqrt()*(2*h).sinh()/(2*norm)
        b = ((2*h).sinh()/2+h.sinh())/norm
        e = ((2*h).sinh()/2-h.sinh())/norm
        d = arb(2)/5 if tied else ((2*h).cosh()-h.cosh())/norm
        p = (4*a*a+(b+e)**2).sqrt()
        q = b-e
        high = ((1+d)**2-p*p)
        low = ((1-d)**2-q*q)
        assert high > 0 and low > 0
        delta = t*(high/low).log()/2
        plus = t*(p/(1+d)).atanh()
        minus = t*(q/(1-d)).atanh()
        weight = plus.cos()*minus.sin()-(b+e)/p*plus.sin()*minus.cos()
        return (1-g*g)*alpha.sin()*(1+g)/2*weight*delta.cos()


def test_reference_mismatch():
    # Average the observed parity product, as in the actual reader. A BC
    # term of the tied reference cancels only after summing over left.
    for tied in (False, True):
        for k in (1, 2):
            predicted = sector_score(tied, k)
            assert predicted.rad() < 1e-36
            scores = []
            for left, middle, right in product(SIGNS, repeat=3):
                h = centred_log(mixture(left, middle, right, tied))
                change = moved(h, k)
                receiver = G*(cos(ALPHA)*X+sin(ALPHA)*Y+Z/2)
                inside = (V*Y+U*Z)/2
                t = np.trace(change @ tensor(receiver, inside, inside, Z/2))
                scores.append(left*middle*right*t)
            close(np.mean(scores), float(predicted))
            if tied:
                assert np.ptp(np.real(scores)) > .01
            row = data()[3 if tied else 2]
            low, high = interval(row["fresh"][9*(k-1)+7])
            if tied:
                assert high < 0 < predicted
            else:
                assert low < predicted < high


def test_controls():
    rows = data()
    assert sum(len(row[name]) for row in rows for name in ("X", "Y", "Z", "fresh")) == 189
    ordinary, tied, cut = rows[2:]
    assert interval(ordinary["X"][7])[1] < interval(tied["X"][7])[0]
    t, w = map(interval, ordinary["fresh"][-2:])
    ct, cw = map(interval, cut["fresh"][-2:])
    assert t[1] < ct[0] and t[1]-G*w[0] < 0
    assert ct[0]-G*cw[1] < 0 < ct[1]-G*cw[0]
    # Secondary question on the same confidence region. Odd extra
    # windings preserve the pair but flip the first transverse reading.
    low, _ = interval(ordinary["fresh"][5])
    assert 2*G*G-probe_means(1, False)[5] < low
