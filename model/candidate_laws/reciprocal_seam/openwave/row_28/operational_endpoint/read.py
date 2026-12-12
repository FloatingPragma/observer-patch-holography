"""Finite rational reconstruction of the missing constant flux mode."""

from fractions import Fraction as Q
from hashlib import sha256
from math import lcm
import json
from pathlib import Path

import sympy as sp

from model.candidate_laws.reciprocal_seam.openwave.row_28.quantum_words import survey
from model.candidate_laws.reciprocal_seam.openwave.row_29.forced_step import (
    forced_step as charts,
)

HERE = Path(__file__).resolve().parent
RUNS = HERE.parents[2] / "runs"
MANIFEST = "dd98ef3fee08a642666aa16e93f2113458f986dc3bd88e3c99f010314e80107a"


def dot(x, y):
    return sum(v * y[i] for i, v in x.items())


def readbacks(cols, areas, weights, receivers, last):
    """Unit circulation returned per launch, from exact staggered free steps."""
    links = set().union(*cols)
    electric = {
        i: sum(w * cols[j].get(i, 0) for j, w in weights.items()) for i in links
    }
    magnetic = [Q(0)] * len(cols)
    data = []
    for _ in range(last + 1):
        data.append([Q(dot(cols[j], electric)) for j in receivers])
        for j, c in enumerate(cols):
            magnetic[j] -= dot(c, electric) / (3 * areas[j])
        for c, v in zip(cols, magnetic):
            for i, b in c.items():
                electric[i] += b * v / 3
    return data


def moments(returns):
    """Undo the wave polynomials to obtain moments of M=K/9."""
    pol, prev = [1], [1]
    out = []
    for value in returns:
        assert abs(pol[-1]) == 1
        out.append((value - sum(a * b for a, b in zip(out, pol))) * pol[-1])
        nxt = [2 * x for x in pol] + [0]
        for i, x in enumerate(pol):
            nxt[i + 1] -= x
        for i, x in enumerate(prev):
            nxt[i] -= x
        prev, pol = pol, nxt
    return out


def polynomial(cols, areas, links):
    """Propose a certificate. Its verification uses only the scalar record."""
    c = sp.zeros(links, len(areas))
    for j, col in enumerate(cols):
        for i, v in col.items():
            c[i, j] = v
    f = (c.T * c) * sp.diag(*[sp.Rational(1, 9) / a for a in areas])
    u = lcm(*(9 * a.numerator for a in areas))
    p = [v * u**i for i, v in enumerate((f * u).charpoly().all_coeffs()[::-1])]
    assert p[0] == 0 and p[1] != 0
    return [Q(v) for v in p[1:]]


def check(returns, p):
    m = moments(returns)
    assert p[0] != 0 and len(m) == 2 * len(p) - 1
    # Evaluate ||P(M)x||² by the measured moments, keeping all terms.
    assert (
        sum(t * sum(s * m[i + j] for j, s in enumerate(p)) for i, t in enumerate(p))
        == 0
    )
    return -sum(a * b for a, b in zip(p[1:], m)) / (9 * p[0])


def complete(level, changed=False):
    g, r, e = charts.archive(level)
    c = charts.sphere_chart("observer 0", "registered", g, r, e)
    cols, areas = c.curl, list(c.areas)
    # Select a simple face at 0, time the two loop impulses separately.
    j = next(
        i
        for i, col in enumerate(cols)
        if areas[i] == 1 and len(col) == 6 and any(0 in c.seams[t] for t in col)
    )
    if changed:
        # Remove an amount equal to all outsiders' corners from another face.
        k = max((i for i in range(len(areas)) if i != j), key=areas.__getitem__)
        areas[k] -= Q(len(g) - len(c.owners), 2)
        assert areas[k] > 0
    assert j == 1 and level == 2
    p = polynomial(cols, areas, len(c.seams))
    bank = readbacks(cols, areas, {j: 1}, [j], 2 * (len(p) - 1))
    x = [v[0] for v in bank]
    response = check(x, p)
    w = 1 / (1 - response)
    assert w == sum(areas)
    return dict(
        level=level,
        owners=len(g),
        reachable=len(c.owners),
        changed=changed,
        source=[list(c.seams[t]) for t in cols[j]],
        degree=len(p) - 1,
        record_hash=sha256(str(list(map(str, x))).encode()).hexdigest(),
        first=list(map(str, x[:3])),
        response=str(response),
        area=str(w),
    )


def bound(returns):
    """Variational lower bound on xᵀ K⁺x from scalar measurements."""
    m = moments(returns)
    n = len(m) // 2
    g = sp.Matrix(n, n, lambda i, j: m[i + j + 1])
    v = sp.Matrix(m[:n])
    a = Q((v.T * g.inv() * v)[0]) / 9
    assert a > 0
    return a


def local():
    raw = survey.HERE / "readings.json"
    assert (
        sha256(raw.read_bytes()).hexdigest()
        == "9958ed6e409079d2bba7f084a807d314a816a1971e16e601698bd550a78ec9b8"
    )
    rec = json.loads(raw.read_text())
    assert rec["survey_sha256"] == survey.digest(survey.HERE / "ports.json")
    # Every enrolled dart on the sampled faces is in the observer component.
    peers = dict(json.loads((survey.HERE / "ports.json").read_text())["rows"])
    seen = {1597151118}
    todo = list(seen)
    while todo:
        for v, _, code in peers[todo.pop()]:
            if code != 3 and v in peers and v not in seen:
                seen.add(v)
                todo.append(v)
    assert len(seen) == len(peers) == 378
    cols, counts, depth = survey.restore()
    areas = [Q(n, 6) for n in counts]
    assert areas[0] == areas[2] == 1 and depth[0] == depth[2] == 0
    assert set(cols[0]).isdisjoint(cols[2])
    values = rec["records"]["signed_circulations_in_billionths"]
    order = rec["records"]["order"]
    replies = []
    for sign in [0, 1, -1]:
        idx = order.index([sign, 1])
        table = readbacks(cols, areas, {0: sign, 2: 1}, [0, 2], 8)
        for t, pair in enumerate(table):
            assert [round(3 * 10**9 * q) for q in pair] == values[t][idx]
        x = [b + sign * a for a, b in table]
        b = bound(x[:8])
        area = 1 + abs(sign)
        assert b < area
        lower = (1 + sign) ** 2 / (area - b)
        replies.append(
            dict(
                left=sign,
                right=1,
                returns=list(map(str, x)),
                response_floor=str(b),
                area_floor=str(lower),
            )
        )
    return dict(manifests=rec["manifests"], owners=survey.SOURCE, records=replies)


def result():
    assert sha256((RUNS / "manifest.json").read_bytes()).hexdigest() == MANIFEST
    native = complete(2)
    shifted = complete(2, True)
    assert native["response"] == "159/160"
    assert shifted["response"] == "315/317"
    assert native["record_hash"] != shifted["record_hash"]
    return dict(
        release="20261203-electric-seams-v1",
        complete_manifest_sha256=MANIFEST,
        level2=[native, shifted],
        level202=local(),
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Use assertions")
    print(json.dumps(result(), indent=2))
