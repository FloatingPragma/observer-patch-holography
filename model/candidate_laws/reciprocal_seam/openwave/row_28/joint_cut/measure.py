"""Absolute electric boundary and strict stocks on two neighbouring Level 202 homes."""

import argparse
import json
from pathlib import Path

from mpmath import iv
import sympy as sp

from ..charge_routes import measure as routes
from ..reference_entropy.measure import enclose
from ..reference_entropy.undriven import measure as primary

HERE = Path(__file__).resolve().parent
INSIDE = (1597172492, 1597172495)
PORTS = "3e93bc1a60596c9d8e10fc927f3e326ec2723c48f06fde866ed59bd4b83c99dd"
PANEL = "7e88afd580a5c32375bbf9d45b3cea7ceadcc73d690c3cad46705da93915d0ca"


def boundary(mounted=None):
    assert routes.digest(routes.PORTS) == PORTS and routes.digest(routes.PANEL) == PANEL
    if mounted:
        assert routes.sample(mounted) == json.loads(routes.PANEL.read_bytes())
    rows = dict(json.loads(routes.PORTS.read_bytes())["rows"])
    data = routes.deposited()
    code = primary.native(0)
    assert [shift for a, b, shift in code] == [0, -3]
    crossing, interior, refused = [], [], []
    for u in INSIDE:
        assert data[u][0] == 0
        for i, (v, k, status) in enumerate(rows[u]):
            assert rows[v][k] == [u, i, status]
            f, g = data[u][2][i], data[v][2][k]
            if status == 3:
                assert f == g == -128
                refused.append([u, v])
                continue
            assert f == -g and status in (0, 1)
            if status == 1:
                assert data[v][0] == 2 and f in (0, -3)
                assert data[u][2][6] == f and data[v][2][6] == -3 - f
            else:
                assert f == 0
            if v in INSIDE:
                assert status == 0
                interior.append([u, v])
            else:
                crossing.append([u, v, status, f])
    assert len(interior) == 2 and len(refused) == 1
    assert [s for u, v, s, f in crossing] == [1, 0, 1]
    assert len({z for u, v, s, f in crossing if s for z in [u, v]}) == 4
    return crossing, refused


def block(crossing):
    cols, n, _ = routes.survey.restore()
    edges = [tuple(sorted((u, v))) for u, v, s, f in crossing]
    faces = [j for j, col in enumerate(cols) if any(e in col for e in edges)]
    t = sp.Matrix(
        [
            [cols[j].get(e, 0) * (1 if u < v else -1) for j in faces]
            for (u, v, s, f), e in zip(crossing, edges, strict=True)
        ]
    )
    assert t.shape == (3, 3) and t.rank() == 2 and sp.ones(1, 3) * t == sp.zeros(1, 3)
    assert all(
        sum(abs(x) for x in t.row(i)) == 2 and sum(t.row(i)) == 0 for i in range(3)
    )
    a = sp.diag(*(sp.Rational(n[j], 6) for j in faces))
    g = sp.Matrix(
        [
            [sum(x * cols[j].get(e, 0) for e, x in cols[i].items()) for j in faces]
            for i in faces
        ]
    )
    return faces, t, a, g


def bounds(t, a, g):
    d = sp.Matrix([1, 0, -1])
    z = sp.Matrix([-3, 7, -3]) / 10
    assert t * z == d
    s = z.dot(a * z)
    m = z.dot(g * z)
    upper = s * m - m * m / 36
    norm = d.dot(t * a.inv() * t.T * d)
    lower = d.dot(d) ** 4 / (norm * (d.dot(d) + norm / 27))
    assert 4 < lower < upper < sp.Rational(4326, 1000) ** 2
    # The two ambiguous words together have prior 1/2.
    affinity_lo = iv.exp(-iv.mpf(4326) / 8000)
    affinity_hi = iv.exp(-iv.mpf(2) / 8)
    p = (1 - iv.sqrt(1 - affinity_lo**2)) / 2
    entropy_lo = (-p * iv.ln(p) - (1 - p) * iv.ln(1 - p)) / 2
    entropy_hi = iv.ln(2) * affinity_hi / 2
    return dict(
        trial_z=list(map(str, z)),
        s=str(s),
        m=str(m),
        norm_y_squared=str(norm),
        mahalanobis_fourth=list(map(str, (lower, upper))),
        mean_conditional_nats_billionths=[
            enclose(entropy_lo)[0],
            enclose(entropy_hi)[1],
        ],
        total_only_stock_nats_billionths=enclose(iv.ln(2) / 2),
        stock_without_field_nats_billionths=enclose(iv.ln(2) * 2),
        given_sharp_changes_stock_nats=0,
    )


def record(mounted=None):
    aperture = primary.record()
    assert aperture["crossing_births"] == 412
    crossing, refused = boundary(mounted)
    faces, t, a, g = block(crossing)
    return dict(
        release=routes.RELEASE,
        manifests=routes.survey.PRIOR["manifests_sha256"],
        ports_sha256=PORTS,
        panel_sha256=PANEL,
        aperture_panel_sha256=primary.DIGEST,
        aperture_crossing_births=aperture["crossing_births"],
        inside=list(INSIDE),
        boundary_u_v_strict_sharp_change=crossing,
        abstained=refused,
        faces=faces,
        incidence=t.tolist(),
        area=a.diagonal().tolist()[0],
        gram=g.tolist(),
        declared_action=18,
        **bounds(t, a, g),
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    parser = argparse.ArgumentParser()
    parser.add_argument("--archive", type=Path)
    print(json.dumps(record(parser.parse_args().archive), indent=2, default=int))
