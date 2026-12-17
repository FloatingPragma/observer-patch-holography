"""Two exterior visits predict the ordered electric responses of eight field dates."""

import argparse
import json
from fractions import Fraction as F

import sympy as sy
from flint import nmod_mat

from ...openwave.row_26 import q_action as qa
from ...openwave.row_26 import q_release as qr
from .rail_collar import HERE, LABELS, SCALE, Cut, digest, serial

BASE = (0, 1, 2, 4, 5)
HORIZON = 7
PRIME = 1000003


def encode(matrix):
    return [serial(row) for row in matrix.tolist()]


def decode(rows):
    return sy.Matrix([[F(x) for x in row] for row in rows])


def coordinates(c):
    a = c.inc[:5, list(BASE)]
    assert abs(a.det()) == 1
    basis = a.inv() * c.inc[:5, :]
    assert c.inc[:, list(BASE)] * basis == c.inc
    return basis


def window(c):
    """Count the complete layers. A closed walk of length at most six uses at most three."""
    g = c.graph
    n = len(g.area)
    starts = set(c.inner)
    covered = set(starts)
    sizes = [len(starts)]
    for _ in range(3):
        layer = {g.index[e[::-1]] for i in starts for e in g.boundary[i]} - covered
        covered |= layer
        starts = layer
        sizes.append(len(layer))
    assert len(covered) == n and sizes == [6, 11, 18, 41]
    V = sy.zeros(n, n)
    for i, bd in enumerate(g.boundary):
        w = sy.Rational(1, 9 * g.area[i])
        V[i, i] = 2 - len(bd) * w
        for d in bd:
            if d[::-1] in g.index:
                V[i, g.index[d[::-1]]] += w
    return sizes, sy.SparseMatrix(V)


def predict(c, inputs):
    """Each column is a corrected exterior packet, for five launch links only."""
    a = coordinates(c)
    _, V = window(c)
    out = {}
    for key, view in c.views.items():
        # For a magnetic kick, summing the magnetic changes to date gives
        # the same corrected crossing data on these two dates. The opening
        # magnetic difference has no support on a belt or outer face.
        packet = inputs[key]
        if packet.shape != (54, len(BASE)) or not packet[:45, :].is_zero_matrix:
            raise ValueError("Not a sharp tree phase at the opening")
        m = sy.Matrix.hstack(*[-view.invert(packet[:, j]) for j in range(len(BASE))])
        if not m[6:, :].is_zero_matrix:
            raise ValueError("A launch extends outside the registered central faces")
        first = c.mass.inv() * m
        u = first.col_join(sy.zeros(V.rows - 17, len(BASE)))
        old = sy.zeros(*u.shape)
        rows = [sy.zeros(10, 10)]
        for _ in range(HORIZON):
            rows.append(c.inc.T * u[:17, :] * a)
            u, old = V * u - old, u
        out[key] = rows
    return out


def collect(c, g, opening, sign, edge, steps):
    """Full quantized mean displacement on Q copies. Material remains held."""
    z = [F()] * len(g.area)
    for d, factor in [(edge, -1), (edge[::-1], 1)]:
        i = g.index[d]
        z[i] = factor * sign * 18 * qa.PHASE / (3 * g.area[i])
    rows = [(opening, z)]
    for _ in range(steps):
        rows.append(qr.fb.step(g, rows[-1]))
    for d in c.edges:
        assert rows[1][0][d] == qa.phase_probe(g, opening, edge, d, 18, sign * qa.PHASE)
    return rows


def electric(c, rows):
    return sy.Matrix([[e[d] for d in c.edges] for e, _ in rows])


def observe(c, g, opening, k, steps):
    minus, plus = [collect(c, g, opening, sign, c.edges[k], steps) for sign in (-1, 1)]
    lo, hi = electric(c, minus), electric(c, plus)
    response = (lo - hi) / (2 * qa.PHASE)
    assert response[0, :].is_zero_matrix
    data = {}
    if steps >= 2 and k in BASE:
        # Use only the exterior electric entries. Quantize the raw readings
        # before subtraction for a separate resolution check.
        for scale in (None, SCALE):
            left, right = [c.surface(trace[:3], scale) for trace in (minus, plus)]
            for name, view in c.views.items():
                packet = (left[name] - right[name]) / (2 * qa.PHASE)
                if scale is None:
                    data[name] = packet
                else:
                    assert view.invert(data[name]) == view.invert(
                        packet, round_curls=True
                    )
    return response, data, lo, hi


def ordered(rows, ids=BASE):
    n = len(rows)
    ids = list(ids)
    return sy.Matrix.vstack(
        *[
            sy.Matrix.hstack(
                *[
                    (rows[t - s] if t >= s else -rows[s - t].T)[ids, ids]
                    for t in range(n)
                ]
            )
            for s in range(n)
        ]
    )


def finite_certificate(rows):
    K = ordered(rows)
    assert K.T == -K
    p = PRIME
    assert sy.isprime(p)
    reduced = nmod_mat(
        [[int(x.p) * pow(int(x.q), -1, p) % p for x in row] for row in K.tolist()], p
    )
    det = int(reduced.det())
    if not det:
        raise ValueError("No nondegeneracy certificate at this prime")
    return {"variables": K.rows, "prime": p, "determinant_mod_prime": det}


def make(mount=False):
    c = Cut(mount)
    p, h, panel, ix = qr.apparatus()
    g = p.chart
    assert [h[k] for k in LABELS] == c.homes
    assert p.faces["runs"]["level202-r3000"] == c.meta["manifest_sha256"]
    c.meta["inputs"].update(
        {f.name: digest(f) for f in (HERE / "rail_collar.json", qa.OUT, qr.OUT)}
    )
    assert len(g.area) > len(c.graph.area)
    # Establish all required face orientations on the independent Q window.
    for i in c.graph.boundary:
        j = g.index[i[0]]
        assert set(i) == set(g.boundary[j])
    links = [LABELS[i] + LABELS[j] for i, j, *_ in c.tree]
    first = qr.sharp(h, panel, ix[0], False)
    records = {}
    raw = {}
    for k in BASE:
        records[k] = observe(c, g, first, k, HORIZON)
        raw[links[k]] = {name: serial(packet) for name, packet in records[k][1].items()}
    inputs = {
        name: sy.Matrix.hstack(*[records[k][1][name] for k in BASE]) for name in c.views
    }
    results = predict(c, inputs)
    assert results["left"] == results["right"]
    R = results["left"]
    assert all(M.is_symmetric() for M in R)
    assert R[1] == 54 * c.inc.T * c.mass.inv() * c.inc
    # Only here use direct receiver readings and the other five launches.
    a = coordinates(c)
    signed = {}
    for k, link in enumerate(links):
        if k not in records:
            records[k] = observe(c, g, first, k, HORIZON)
        observed, _, lo, hi = records[k]
        assert observed == sy.Matrix.vstack(*[M[k, :] for M in R])
        signed[link] = {"minus": encode(lo), "plus": encode(hi)}
        for z in (lo, hi):
            residual = z - z[:, list(BASE)] * a
            assert all(residual[j, :] == residual[0, :] for j in range(1, HORIZON + 1))
    centers = {}
    for tag, index in zip(qr.NAMES, ix, strict=True):
        ref = qr.sharp(h, panel, index, False)
        y = sy.Matrix([[ref[d] for d in c.edges]])
        change = y - y[:, list(BASE)] * a
        centers[tag] = serial(change)
        material = dict(zip(panel.owners, panel.words[index], strict=True))
        q = [1 if material[h[u]] == 1 else -3 for u in "ABCD"]
        assert list(change) == [0, 0, 0, q[2], 0, 0, q[0], q[1], q[2] + q[3], 1]
        if tag == qr.NAMES[0]:
            continue
        for k, e in enumerate(c.edges):
            for j, d in enumerate(c.edges):
                diff = qa.phase_probe(g, ref, e, d, 18, -qa.PHASE) - qa.phase_probe(
                    g, ref, e, d, 18, qa.PHASE
                )
                assert diff == 2 * qa.PHASE * R[1][k, j]
    return {
        "scope": "2a. Sharp Q closures, equal covariance, paired electric phase control, zero difference in opening electric means. Two exterior visits after baseline for five controls. No clock conversion.",
        "source": c.meta,
        "links": links,
        "opening": qr.NAMES[0],
        "phase": str(qa.PHASE),
        "incidence_layers": window(c)[0],
        "direct_faces": len(g.area),
        "base": [links[i] for i in BASE],
        "projection": encode(a),
        "static_parts": centers,
        "exterior": raw,
        "commutators": [encode(row) for row in R],
        "certificate": finite_certificate(R),
        "held_ordered_entries": HORIZON * 100,
        "unseen_launch_entries": HORIZON * 50,
        "other_closure_entries": 300,
        "direct": signed,
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--verify-mount", action="store_true")
    print(json.dumps(make(parser.parse_args().verify_mount), indent=2))
