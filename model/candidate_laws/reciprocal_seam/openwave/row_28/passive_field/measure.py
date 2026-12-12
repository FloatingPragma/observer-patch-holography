"""Bound the field entropy of two quiet unit faces on every c2-c5 completion."""

import argparse
from fractions import Fraction as Q
import json
from pathlib import Path

from mpmath import iv
import sympy as sp

from model.candidate_laws.reciprocal_seam.openwave.row_28.charge_routes import (
    measure as routes,
)
from model.candidate_laws.reciprocal_seam.openwave.row_28.reference_entropy.measure import (
    enclose,
)

HERE = Path(__file__).resolve().parent
PORTS = "3e93bc1a60596c9d8e10fc927f3e326ec2723c48f06fde866ed59bd4b83c99dd"


def local(mounted=None):
    assert routes.digest(routes.PORTS) == PORTS
    if mounted:
        assert routes.sample(mounted) == json.loads(routes.PANEL.read_bytes())
    rows = dict(json.loads(routes.PORTS.read_bytes())["rows"])
    cols, n, _ = routes.survey.restore()
    (seam,) = set(cols[0]) & set(cols[1])
    assert seam == (1597150785, 1597151106)
    assert n[:2] == [6, 6]
    owners = {v for c in cols[:2] for e in c for v in e}
    assert routes.HOME in owners and len(owners) == 10
    assert all(status != 1 for v in owners for _, _, status in rows[v])

    def gram(a, b):
        return sum(x * b.get(e, 0) for e, x in a.items())

    neighbours = [
        i for i, col in enumerate(cols) if any(gram(a, col) for a in cols[:2])
    ]
    assert neighbours == list(range(7))
    g = sp.Matrix(7, 7, lambda i, j: gram(cols[i], cols[j]))
    assert all(sum(g.row(i)) == 0 for i in (0, 1))
    m1 = g[:2, :2]
    m2 = (g * sp.diag(*(sp.Rational(6, d) for d in n[:7])) * g)[:2, :2]
    # A unit flow between the two faces using only the visible dual edges.
    lap = g - sp.diag(*[sum(g.row(i)) for i in range(7)])
    source = sp.Matrix([1, -1, 0, 0, 0, 0, 0])
    voltage = (lap[:6, :6].inv() * source[:6, :]).col_join(sp.zeros(1, 1))
    assert lap * voltage == source
    cost = (voltage.T * source)[0]
    assert cost == sum(
        -g[i, j] * (voltage[i] - voltage[j]) ** 2 for i in range(7) for j in range(i)
    )
    return sorted(owners), seam, m1, m2, voltage, cost


def bound(m1, m2, cost):
    u, w = sp.Matrix([1, -1]), sp.Matrix([1, 1])

    def form(x, m, y):
        return Q(x.dot(m * y) / 2)

    mu = form(u, m1, u)
    var = form(u, m2, u) - mu**2
    omega2 = m1 - m2 / 36
    assert var > Q(9, 4)
    assert abs(form(u, omega2, w)) < Q(1, 60) and form(w, omega2, w) > 4
    # ||r|| <= 1/30 would contradict the variance of the measured difference.
    assert 6 * Q(1, 30) + 18 * (Q(1, 240) + 3 * Q(1, 30) / 4) < Q(3, 4)
    lower = 1 + Q(1, 8100)
    squared_ceiling = form(u, omega2, u) * (Q(cost) / 2 + Q(1, 27))
    upper = Q(108115679, 100000000)
    assert lower**2 < squared_ceiling < upper**2

    def occupation(x):
        return (iv.sqrt(iv.mpf(x.numerator) / x.denominator) - 1) / 2

    lo, hi = map(occupation, (lower, upper))

    def entropy(x):
        return (1 + x) * iv.ln(1 + x) - x * iv.ln(x)

    assert entropy(hi).b < iv.mpf("0.098021").a
    return dict(
        sixteen_nu_fourth_ceiling=str(squared_ceiling),
        four_nu_squared=[str(lower), str(upper)],
        entropy_nats_billionths=[enclose(entropy(lo))[0], enclose(entropy(hi))[1]],
        max_eigenvalue_lower_billionths=enclose(1 / (1 + hi))[0],
        distance_to_flat_factor_lower_billionths=enclose(1 / (1 + hi) - iv.mpf(1) / 2)[
            0
        ],
    )


def record(mounted=None):
    iv.dps = 50
    owners, seam, m1, m2, v, cost = local(mounted)
    return dict(
        release=routes.RELEASE,
        manifests=routes.survey.PRIOR["manifests_sha256"],
        ports_sha256=PORTS,
        owners=owners,
        shared_seam=list(seam),
        moments=[list(map(str, m)) for m in (m1, m2)],
        voltage=list(map(str, v)),
        unit_flow_cost=str(cost),
        **bound(m1, m2, cost),
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    ap = argparse.ArgumentParser()
    ap.add_argument("--archive", type=Path)
    print(json.dumps(record(ap.parse_args().archive), indent=2))
