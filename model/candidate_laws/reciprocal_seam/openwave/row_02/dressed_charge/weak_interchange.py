"""Two delivered rail qubits on a three-contact junction, with packet and chart controls."""

from collections import Counter
from functools import cache
from itertools import combinations, permutations, product
import json
from math import sqrt

import numpy as np
import sympy as sp

from ....electric import CHARGE_THIRDS as Q, swap_term
from . import weak_rail as rail, weak_site as site

c = rail.c
A, B, H, J = site.A, *site.PEERS
CROSS = (H, B, J, H, B, J)
RETURN = (H, B, J, J, B, H)
SECOND = ((998, 999), (665, 998), (665, B), (665, 998), (998, 999))
IDENTITY = np.arange(12)
TURN = np.array([9, 5, 6, 10, 7, 1, 2, 4, 11, 0, 3, 8])
HALF = np.array([3, 6, 5, 0, 11, 2, 1, 8, 7, 10, 9, 4])
INVERT = IDENTITY ^ 3


def delivery():
    """Stage two negatives on one aperture and clear both side receivers."""
    q = c.relay.q
    source = c.delivery()
    core, edges, ids, stocks, field, d, _, report = site.source()
    assert source["relay_sha256"] == site.RELAY
    # Keep a complete field account from the sharp balanced copy. Use the
    # first-rail delivery as representative once both writes agree.
    setting = [(645, 653), (694, 700)] + list(map(tuple, report["park"])) + q.MOVES
    before, first, _ = q.stroke(stocks, edges, setting)
    arrived, both, _ = q.stroke(first, edges, q.MOVES[::-1])
    assert [arrived[edges.index(e)] for e in core] == list(rail.routes("00"))
    assert [both[i] for i in (A, B, H, J, 665, 689, 999)] == [5, 4, 4, 1, 0, 0, 5]
    clear = ((665, B), (H, 691), (689, 691), (H, 691))
    away, start, _ = q.stroke(both, edges, clear)
    assert not any(away) and start == {**both, B: 0, H: 0, 665: 4, 689: 4}
    # Both rail transpositions restore every intermediate even for an
    # arbitrary spectator tag. The other rail is shuttered at the ends.
    second = sp.Matrix([{(665, B): 3, (665, 998): -3, (998, 999): -3}.get(e, 0)
                        for e in edges])
    for left, right in ((5, 0), (0, 5)):
        for tag in (1, 2, 3):
            initial = {**start, 999: left, 998: tag}
            u, end, tags = q.stroke(initial, edges, SECOND)
            v, final, extra = q.stroke({**end, B: 0, 999: right}, edges, SECOND)
            assert end == {**initial, B: left, 999: 0} and final == {**end, B: right}
            assert tags == extra == {i: {B: 999, 999: B}.get(i, i) for i in ids}
            assert u+v == second
    park, loaded, _ = q.stroke({**start, B: 5, 999: 0}, edges, ((J, 999),))
    assert loaded == {**start, B: 5, J: 0, 999: 1}
    change = np.array(before+arrived+away+second+park, float).ravel()
    np.testing.assert_allclose(d@(field+change), [Q[loaded[i]] for i in ids], atol=1e-9, rtol=0)
    return source, {e: int(x) for e, x in zip(edges, change, strict=True) if x}


@cache
def packet():
    """The successful isometry in the uniform-D alternating-colour columns."""
    _, m, attenuation = rail.channel()
    raw = c.line_basis(1) @ m @ attenuation
    p = float(np.sum(raw[:, 0]**2))
    np.testing.assert_allclose(raw.T @ raw, p*np.eye(2), atol=1e-13, rtol=0)
    return p, raw/sqrt(p)


def approximate(columns):
    """Project integer trial columns into the four-type with even inversion."""
    scale = 2**24
    trial = np.rint(scale*columns).astype(np.int64)
    assert np.max(abs(trial)) <= scale
    group = c.angular.actions()[0]
    adj = c.angular.w.ob.marker.geometry()[0]
    assert np.array_equal(adj, adj[INVERT][:, INVERT])
    assert all(np.array_equal(INVERT[p], p[INVERT]) for p in group)
    v = sum(c.angular.w.ob.character(p)*rotate(p, trial) for p in group)
    return v+rotate(INVERT, v), 30*scale


def residual_bound(v, den):
    # The worst residual entry is bounded by (60*10**6+9951568)*4*60*4*2**24.
    # This fits int64. Square as Python ints.
    residual = 10**6*(c.chamber()[0] @ v)-9951568*v
    assert sum(int(x)**2 for x in residual.flat)*2000**2 < (48432*den)**2


def split_bound():
    """Integer certificate for all 66 choices of two slots and every line vector."""
    v, den = approximate(c.line_basis(1))
    residual_bound(v, den)
    v = v.astype(object)
    gram = sp.Matrix(v.T @ v)
    assert ((1001*den)**2*sp.eye(4)-1000**2*gram).is_positive_definite
    for i, j in combinations(range(12), 2):
        part = v[~np.isin(c.WORDS, [i, j]).any(axis=1)]
        gram = sp.Matrix(part.T @ part)
        assert (1000**2*gram-(549*den)**2*sp.eye(4)).is_positive_definite
    assert 10*1097**2 > 3*2002**2
    return sp.Rational(3, 80)


def rail_rank(w, den):
    """Both turn parities enter the line. The injection scale cancels."""
    adj = c.angular.w.ob.marker.geometry()[0]
    odd = np.eye(12, dtype=np.int64)[:, list(rail.PORTS)]
    odd = odd-odd[INVERT]
    assert np.array_equal(adj @ adj @ odd, 5*odd)
    # In the slow projection the two columns are (adj + sqrt(5) I) on
    # the odd ports, up to scale. Expand each determinant in Z[sqrt(5)].
    rgb, lower = c.WORDS[:, :3], c.WORDS[:, 3]
    free = ~np.isin(rgb, rail.PORTS).any(axis=1)
    u, v = adj @ odd, odd

    def wedge(x, y):
        a, b = x[rgb, 0], y[rgb, 1]
        return free*((a[:, 1]-a[:, 0])*(b[:, 2]-b[:, 0])-(a[:, 2]-a[:, 0])*(b[:, 1]-b[:, 0]))

    base, root = wedge(u, u)+5*wedge(v, v), wedge(u, v)+wedge(v, u)
    for sign in (-1, 1):
        select = (lower == rail.PORTS[0]).astype(int)+sign*(lower == rail.PORTS[1])
        a, b = base*select, root*select
        assert int(a@a+5*(b@b))+2*sp.sqrt(5)*int(a@b) < 60**2
        assert int(w@a)+sp.sqrt(5)*int(w@b) > 7*den


def exclude_minus():
    """No slot permutation acts as minus identity on the accepted rail plane."""
    group = c.angular.actions()[0]
    assert any(np.array_equal(HALF, p) for p in group)
    assert np.array_equal(HALF[HALF], IDENTITY) and c.angular.w.ob.character(HALF) == 0
    assert tuple(HALF[INVERT][list(rail.PORTS)]) == rail.PORTS
    v, n = approximate(packet()[1][:, :1])
    w, den = (v+rotate(HALF, v)).ravel(), 2*n
    residual_bound(w, den)
    norm2 = sum(int(a)**2 for a in w)
    assert (999*den)**2 < 1000**2*norm2 < (1001*den)**2
    assert norm2 < 2**63  # Also bounds the absolute dot sums with signed permutations.
    rail_rank(w, den)
    bins = ((0, 3), (4, 7, 8, 11), (1, 2, 5, 6), (9, 10))
    weights = [sum(int(a)**2 for a in w[c.WORDS[:, 3] == i]) for i in IDENTITY]
    for first, last in combinations(bins, 2):
        assert all(200*(weights[j]-weights[i]) > den**2 for i, j in product(first, last))
    checked = 0
    for images in product(*map(permutations, bins)):
        p = IDENTITY.copy()
        for slots, image in zip(bins, images, strict=True):
            p[list(slots)] = image
        assert 2*int(w @ rotate(p, w[:, None]).ravel()) > -den**2
        checked += 1
    return checked


def bundle(outward):
    """Write from twelve presented slots, with all internal permutations undone."""
    total = 0
    for stock in (1, 2, 3, 5, 6) + (0,)*7:
        x, y = (stock, 0) if outward else (0, stock)
        term = swap_term(x, y, total)
        assert (term.left, term.right, term.amplitude, term.collar) == (y, x, 1, None)
        total = term.flux
    return total


def tour(order, charts, exterior=False):
    """Propagate the packet labels solely to audit where each input ends up."""
    at = {A: A, B: B, H: None, J: None}
    frame = {i: charts[i] for i in (A, B)}
    writes = {j: 0 for j in site.PEERS}
    hops, phase = [], 1
    for j in order:
        assert (at[A] is None) != (at[j] is None)
        x, y = (A, j) if at[j] is None else (j, A)
        tag = at[x]
        edge = charts[y][np.argsort(charts[x])]
        frame[tag] = edge[frame[tag]]
        # Changed transport only. The auxiliary ordering disappears on a closed loop.
        if exterior:
            phase *= (-1)**sum(at[k] is not None for k in at if A < k < j)
        writes[j] += bundle(x == A)
        at[x], at[y] = None, tag
        hops.append((x, y))
    assert not any(writes.values()) and at[H] is None and at[J] is None
    final = tuple(at[i] for i in (A, B))
    for i in (A, B):
        np.testing.assert_array_equal(np.argsort(charts[i])[frame[at[i]]], IDENTITY)
    return final, Counter(hops), phase


def rotate(p, columns):
    dest, sign = c.action(p)
    out = np.empty_like(columns)
    out[dest] = sign[:, None]*columns
    return out


def chart_control():
    """A proper turn that exchanges the two admission slots."""
    p = TURN
    assert any(np.array_equal(p, g) for g in c.angular.actions()[0])
    assert tuple(p[list(rail.PORTS)]) == rail.PORTS[::-1]
    incoming = rail.preparation()[1]
    np.testing.assert_allclose(rotate(p, incoming), -incoming @ rail.X, atol=1e-13, rtol=0)
    b = packet()[1]
    np.testing.assert_allclose(rotate(p, b), -b @ rail.X, atol=1e-11, rtol=0)
    return b.T @ rotate(p, b)


def relative(exterior=False, turn=False):
    # Nontrivial proper charts on all three remote mouths.
    group = c.angular.actions()[0]
    charts = {A: IDENTITY, B: TURN, H: group[3], J: group[5]}
    direct, control, d = tour(RETURN, charts, exterior)
    result, other, x = tour(CROSS, charts, exterior)
    assert direct == (A, B) and result == (B, A) and control == other
    m = chart_control() if turn else np.eye(2)
    # Build columns from the returned packet labels, in A then B output order.
    zero, one = np.eye(2)
    columns = []
    for a, b in ((zero, zero), (zero, one), (one, zero), (one, one)):
        inputs = {A: a, B: b}
        columns.append(np.kron(m @ inputs[result[0]], inputs[result[1]]))
    return x*d*np.column_stack(columns)


def readings(op):
    """Ideal X-plus probabilities for the route control. No output selection."""
    zero, one = np.eye(2)
    plus, minus = (zero+one)/sqrt(2), (zero-one)/sqrt(2)
    inputs = dict(zero=np.kron(zero, zero), plus=np.kron(plus, plus), minus=np.kron(minus, minus),
                  distinct=np.kron(zero, one), odd=(np.kron(zero, one)-np.kron(one, zero))/sqrt(2))
    signals = {k: v @ op @ v for k, v in inputs.items()}
    signals["private"] = np.trace(op)/4
    return {k: round(float(1+z)/2, 10) for k, z in signals.items()}


def run():
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    source, writes = delivery()
    p, _ = packet()
    proof = c.certificate()
    assert proof["first"] == "(11-sqrt(5))/2" and proof["third"] == "5"
    assert proof["second"] == ["9951567/2000000", "9951568/2000000"]
    return dict(source=source, stage=[[i, j, v] for (i, j), v in sorted(writes.items())],
                line=float(c.detector()[0][1]), one=p, two=p*p,
                split_failure_lower=str(split_bound()), within_bins=exclude_minus(),
                matched=readings(relative()),
                changed=readings(relative(exterior=True)), turned=readings(relative(turn=True)))


if __name__ == "__main__":
    print(json.dumps(run(), indent=2, allow_nan=False))
