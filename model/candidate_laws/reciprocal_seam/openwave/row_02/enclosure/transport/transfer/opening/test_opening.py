"""Check the endpoint by potentials and the signed hops with the native field."""

from fractions import Fraction as F
import json
from math import lcm

import sympy as sp

from model.candidate_laws.reciprocal_seam.electric import ElectricField, swap_term
from model.candidate_laws.reciprocal_seam.openwave.row_02.enclosure.transport.transfer.opening import (
    measure as m,
)

R = json.loads(m.OUT.read_text())
S = R["source"]


def gradient(links, charges):
    sites = sorted({x for edge in links for x in edge})
    d = sp.Matrix([[int(a == x) - int(b == x) for a, b in links] for x in sites[:-1]])
    rhs = sp.Matrix([charges.get(x, 0) for x in sites[:-1]])
    return d.T * (d * d.T).inv(method="DM") * rhs


def test_endpoint_denominators():
    assert R == m.run(S)
    assert S["corners"] == [6, 6, 6, 12, 6, 6] and S["excluded"] == [
        1553777042,
        1553777054,
    ]
    for mask, den, remaining in R["denominators"]:
        links, c, _ = m.chart(S, mask)
        f = gradient(links, {1553777120: 3, 1553777122: -3})
        assert not any(c.T * f) and lcm(*(int(v.q) for v in f)) == den
        # All prime divisors of the rational update denominators can cancel.
        for p in [2, 3] if mask & 8 else [3]:
            while den % p == 0:
                den //= p
        assert den == remaining and (den == 1) == (mask == 0)
    assert [R["denominators"][2**k][-1] for k in range(6)] == [35, 35, 35, 59, 35, 35]
    assert R["denominators"][63][-1] == 144631


def test_two_faces_against_one():
    sites = m.t.SITES
    for mask in (0, 1):
        links, _, _ = m.chart(S, mask)
        faces = [sites[:6]] + S["rims"][:mask]
        for filler in (0, 4):
            labels = {i: filler for e in links for i in e}
            labels[sites[0]] = 5
            labels.update({sites[6 + j]: 1 for j in (0, 2, 4)})

            def static():
                return gradient(links, {x: m.t.Q[tag] for x, tag in labels.items()})

            field = ElectricField(links, dict(zip(links, static())), faces=faces)
            pos = 0
            for index, distance in enumerate((3, -4, 3)):
                if index:
                    field.step()
                for _ in range(abs(distance)):
                    x = sites[pos]
                    pos = (pos + (1 if distance > 0 else -1)) % 6
                    y = sites[pos]
                    term = swap_term(labels[x], labels[y], field.read(x, y))
                    labels[x], labels[y] = term.left, term.right
                    field.apply_term(x, y, term)
            assert pos == 2 and field.enclosed([sites[pos]]) == -3
            assert all(labels[sites[6 + j]] == 1 for j in (0, 2, 4))

            def magnetic():
                return [str(field._magnetic[tuple(f)]) for f in faces]

            assert magnetic() == R["controls"][mask]["release_B"]
            curl = [
                sum(field.read(x, y) for x, y in zip(f, f[1:] + f[:1])) for f in faces
            ]
            b = list(map(F, magnetic()))
            excess = sum((field.read(*e) - F(v)) ** 2 for e, v in zip(links, static()))
            excess += sum(x * x - x * y / 3 for x, y in zip(b, curl))
            assert (
                str(excess / 36)
                == R["controls"][mask]["residual_cost"]
                == ("1/1890" if mask else "0")
            )
            field.step()
            assert magnetic() == R["controls"][mask]["one_wait_B"]
