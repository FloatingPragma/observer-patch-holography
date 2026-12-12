"""Replay both signed boosts from physical swaps and elementary face records."""

from collections import Counter
from fractions import Fraction as Q
import json

import sympy as sp

from ....electric import swap_term
from . import weak_boost as f

star = f.star
CUT = tuple(tuple(sorted(x)) for x in star.WORD)


def raw_faces():
    faces = []
    for path in (star.leak.halo.PARENT, star.leak.halo.HALO):
        for group in json.loads(path.read_bytes())["faces"]:
            signs = Counter()
            for rim in group:
                for a, b in zip(rim, rim[1:]+rim[:1], strict=True):
                    signs[min(a, b), max(a, b)] += 1 if a < b else -1
            faces.append((len(group), [(e, v) for e, v in signs.items() if v]))
    return faces


def start(faces, high):
    edges = {e for _, rim in faces for e, _ in rim}
    inside = set(star.MAIN) | set(dict(star.WORD))

    def potential(i):
        return -int(i in star.MAIN)-int(high and i in inside)

    field = {(a, b): Q(potential(a)-potential(b)) for a, b in edges}
    assert all(not sum(v*field[e] for e, v in rim) for _, rim in faces)
    colours = {pair[int(high)] for pair in star.WORD}
    stocks = {i: 5 if i in star.MAIN else 1 if i in colours else 4 if i in star.UPPERS else 0
              for edge in edges for i in edge}
    return field, stocks


def swap(stocks, field, link):
    a, b = sorted(link)
    term = swap_term(stocks[a], stocks[b], field[a, b])
    field[a, b] = term.flux
    stocks[a], stocks[b] = term.left, term.right


def advance(faces, field, flux, step):
    for i, (_, rim) in enumerate(faces):
        flux[i] -= step*sum(v*field[e] for e, v in rim)
    for (area, rim), b in zip(faces, flux, strict=True):
        if b:
            for e, v in rim:
                field[e] += step*v*b/area


def signed_control(field):
    return (field[CUT[3]]**2+sum(Q(v)*field[e]**2 for e, v in f.WEIGHTS.items()))/36


def test_apparent_mechanical_gap_on_four_delays_and_both_step_sizes():
    faces = raw_faces()
    u = f.setup()
    for step in (Q(1, 3), Q(1, 4)):
        rows = []
        for high in (False, True):
            field, stocks = start(faces, high)
            base = field.copy()
            before = stocks.copy()
            flux = [Q(0)]*len(faces)
            sweep = []
            swap(stocks, field, CUT[3])
            for n in range(1, 5):
                advance(faces, field, flux, step)
                if n == 1:
                    swap(stocks, field, CUT[3])
                assert stocks == before
                sweep.append({e: field[e]-base[e] for e in (*f.WEIGHTS, CUT[3])})
            rows.append(sweep)
        low, _ = start(faces, False)
        for n, (a, b) in enumerate(zip(*rows, strict=True), 1):
            assert all(a[e] == -b[e] for e in a)
            # At 1042 towards 913 the orientation reverses the sorted edge.
            signal = a[CUT[3]]-b[CUT[3]]
            signal += sum(2*low[e]*Q(v)*(b[e]-a[e]) for e, v in f.WEIGHTS.items())
            assert signal/(36*n*step**2) == Q(1, 6)
        assert f.delays(u, sp.Rational(step)) == [sp.Rational(1, 6)]*4


def test_actual_mean_products_and_four_detector_endpoints():
    result = f.run()
    faces = raw_faces()
    assert len(faces) == 100
    assert result["early"] == 56
    assert result["clock"]["gap"] == "1/6"
    for i, face in enumerate(f.PROBES):
        route = result["circuits"][str(face)]
        records = []
        peak = 0
        for sign in (1, -1):
            field, stocks = start(faces, False)
            tags = {j: j for j in stocks}
            before = stocks.copy()
            for a, b in (route if sign > 0 else route[::-1]):
                assert a not in star.MAIN and b not in star.MAIN
                swap(stocks, field, (a, b))
                tags[a], tags[b] = tags[b], tags[a]
                peak = max(peak, sum(x*x for x in field.values()))
            assert stocks == before and all(i == j for i, j in tags.items())
            delta = dict(faces[face][1])
            plain = start(faces, False)[0]
            assert all(v-plain[e] == sign*delta.get(e, 0) for e, v in field.items())
            upper, u_stocks = field.copy(), stocks.copy()
            for e in CUT:
                swap(u_stocks, upper, e)
                peak = max(peak, sum(x*x for x in upper.values()))
            b0, b1 = [Q(0)]*100, [Q(0)]*100
            values = []
            for n in range(4):
                assert b0 == b1
                assert sum(upper[e]**2-field[e]**2 for e in field)/36 == Q(1, 6)
                row = [(1 if b < a else -1)*field[e]
                       for (a, b), e in zip(star.WORD, CUT, strict=True)]
                assert sum(row) == 0
                expected = result["panel"][n][i]
                assert list(map(str, [sign*x for x in row[:5]+[b0[j] for j in f.READ]])) == expected
                values.append(signed_control(upper)-signed_control(field))
                if n < 3:
                    advance(faces, field, b0, Q(1, 3))
                    advance(faces, upper, b1, Q(1, 3))
            records.append(values)
        assert peak == (22, 18, 18, 22, 18, 18)[i]
        odd = [(a-b)/2 for a, b in zip(*records, strict=True)]
        for n in (0, 1):
            measured = odd[n+2]-2*odd[n+1]+odd[n]
            assert str(measured) == result["fitted"][6*n+i][0]
    assert result["fitted"][10] == ["-707/72900"]
    assert result["changed"][10] == ["-2527/921600"]


def test_rank_resolution_and_a_tied_direction_before_the_extra_count():
    rows = f.records(f.setup())
    m = (rows[2]-2*rows[1]+rows[0]).col_join(rows[3]-2*rows[2]+rows[1])
    assert m.rank() == 11
    blind = sp.Matrix([-54, 102, -30, 0, 12, 0, 4, 22, 9, 4, 118])
    assert not any(m[:6, :]*blind) and any(m[6:, :]*blind)
    # Verify the bound using a rational inverse, independent of principal minors.
    left = (m.T*m).inv()*m.T
    assert left*m == sp.eye(11)
    assert ((left*left.T)**8).trace() < 425**16
    assert 132*(4*Q(1, 20000))**2 < Q(1, 425)**2
