"""One integer circulation tests monotone prices on the modes reached from AB."""

import json
from collections import defaultdict
from fractions import Fraction as F
from math import comb, lcm, pi
from pathlib import Path

from . import q_release as q

OUT = Path(__file__).with_suffix(".json")


def linear(*terms):
    result = defaultdict(F)
    for scale, reading in terms:
        for d, v in reading.items():
            result[d] += scale * v
    return {d: v for d, v in result.items() if v}


def inner(x, y):
    return sum(v * y.get(d, 0) for d, v in x.items()) / F(2)


def observed(g, h, s, ids):
    """Read AD and BD, at closure and after each of two free writes."""

    def history(i):
        state = q.sharp(h, s, i, False), [F()] * len(g.area)
        out = [state[0]]
        for _ in range(2):
            assert all(d in g.index for d, v in state[0].items() if v)
            state = q.fb.step(g, state)
            out.append(state[0])
        return out

    return [
        linear((F(1, 4), b), (F(-1, 4), a))
        for a, b in zip(history(ids[0]), history(ids[2]), strict=True)
    ]


def turns(g, coeff):
    ans = defaultdict(F)
    for i, v in coeff.items():
        for d in g.boundary[i]:
            q.fb.add(ans, d, v)
    q.sm.fd.bs.fr.check_charges(ans, {})
    return linear((1, ans))


def face_coefficients(g, v):
    return {
        i: x
        for i, b in enumerate(g.boundary)
        if (x := sum(v.get(d, 0) for d in b) / F(9 * g.area[i]))
    }


def scaled(coeff):
    n = lcm(*(F(x).denominator for x in coeff.values()))
    return n, {i: int(n * x) for i, x in coeff.items() if x}


def design(g, history):
    e, w1, w2 = history
    x = linear((1, e), (-1, w1))
    y = linear((1, w2), (2, e), (-3, w1))
    m1, m2, m3, m4 = inner(e, x), inner(x, x), inner(x, y), inner(y, y)
    mu = m2 / m1
    n, coeff = scaled(face_coefficients(g, linear((1, x), (-mu, e))))
    l, cal = scaled(face_coefficients(g, e))
    assert turns(g, coeff) == linear((n, y), (-n * mu, x))
    assert turns(g, cal) == linear((l, x))
    spread = m3 - mu * m2
    assert spread > 0
    return (
        {
            "moments": [m1, m2, m3, m4],
            "mean": mu,
            "spread": spread,
            "multipliers": [n, l],
            "principal_floor": 4 * n * spread / (6 * 108),
        },
        {"base": {}, "shape": coeff, "gain": cal, "outside": {18: 1}},
    )


def nonmonotone(g, h, s, ids, e):
    """One positive conserved spectral alternative with the same static price."""
    coefficients = [
        F(-28629179879, 10533775516920),
        F(-214165590763, 585209750940),
        F(36019006051, 21674435220),
        F(-2766038141, 1204135290),
        F(1),
    ]
    # Bernstein coordinates of 1+3r on the whole interval [0,4/3].
    bounds = [
        1
        + 3
        * sum(
            v * F(4, 3) ** i * comb(j, i) / comb(5, i)
            for i, v in enumerate(coefficients, 1)
        )
        for j in range(6)
    ]
    assert min(bounds) > F(19, 100)
    powers = [e]
    for _ in coefficients:
        assert all(d in g.index for d in powers[-1])
        powers.append(turns(g, face_coefficients(g, powers[-1])))
    hidden = linear(
        *[(3 * c, w) for c, w in zip(coefficients, powers[1:], strict=True)]
    )
    tests = powers[1:3]
    for i in ids:
        w = q.sharp(h, s, i, False)
        tests.append(linear((1, w), (-w[s.edges[1]], e)))
    projections = [[inner(v, w) for w in powers[1:]] for v in tests]
    assert all(inner(v, hidden) == 0 for v in tests)
    return {
        "monic": coefficients,
        "bernstein": bounds,
        "constraints": projections,
    }, hidden


def visit(h, s, i, add):
    """Sharp preparations are inputs. Release only AB, holding the other links."""
    edge = s.edges[1]
    labels = dict(zip(s.owners, s.words[i], strict=True))
    start = q.sharp(h, s, i, False)
    trial = linear((1, start), (1, add))
    val = trial.get(edge, 0)
    assert val == int(val)
    pair = q.Sector([edge], {x: labels[x] for x in edge}, [int(val)])
    a = pair.evolve(1)
    hop = float(abs(a[1]) ** 2)
    odd = float(abs(a[0] - a[1]) ** 2 / 2)
    jump = pair.fluxes[1][0] - val
    return {
        "electric": int(val),
        "change": int(jump),
        "hop": hop,
        "odd": odd,
        "detuning": pi / 4 * (0.5 - odd) / hop,
    }


def report():
    p, h, s, ids = q.apparatus()
    history = observed(p.chart, h, s, ids)
    data, settings = design(p.chart, history)
    alternative, hidden = nonmonotone(p.chart, h, s, ids, history[0])
    edge = s.edges[1]
    answers = {}
    for name, coeff in settings.items():
        extra = turns(p.chart, coeff)
        rates = {k: visit(h, s, i, extra) for k, i in zip(q.NAMES, ids, strict=True)}
        answers[name] = {
            "turns": [
                [i, list(p.chart.boundary[i][0]), v] for i, v in sorted(coeff.items())
            ],
            "links": len(extra) // 2,
            "largest": max(map(abs, extra.values()), default=0),
            "AB_increment": extra.get(edge, 0),
            "hidden_extra_AD": 4 * inner(hidden, extra) / 108,
            "records": rates,
        }
    return {
        "manifest": p.faces["runs"]["level202-r3000"],
        "contact": list(edge),
        "design": data,
        "alternative": alternative,
        "settings": answers,
    }


if __name__ == "__main__":
    OUT.write_text(json.dumps(report(), indent=2, default=str) + "\n")
