"""Read the energy contrast of a charged delivery from changes of one light quantum."""

import argparse
import cmath
from hashlib import sha256
import json
from math import acos, atan2, cos, exp, prod, sin, sqrt
from pathlib import Path
import subprocess

import sympy as sp

from ..catalogue_balance import listeners as l

HERE = Path(__file__).resolve().parent
A, B, C = 1553752664, 1553752667, 1553752665
ROUTES = [[A, B], [A, B, C], [B, C]]
LAM = (4, 7)
THETA = [acos(1 - v / 18) for v in LAM]
OMEGA = [sqrt(v * (1 - v / 36)) for v in LAM]


def archive(collider):
    get = l.native(l.ARCHIVE, collider.resolve() / "docs/LSS")
    l.geometry(get)
    faces, charges = [], {}
    for start in range(3):
        i, s = l.A, start
        face = []
        for _ in range(6):
            k, p, _, rev, row, e = get(i)
            n, t = p[s], rev[s]
            _, peers, _, back, other, f = get(n)
            assert (peers[t], back[t]) == (i, s)
            assert row[7] >> s & other[7] >> t & 1
            assert row[4 + s] >> 4 == other[4 + t] >> 4 == int({i, n} == {l.A, l.H})
            assert e[s] == -f[t] and row[1] in (0, 1)
            charges[str(k)] = e[6]
            face.append(k)
            i, s = n, (t + 1) % 3
        assert (i, s) == (l.A, start) and len(set(face)) == 6
        faces.append(face)
    assert (
        len(charges) == 13 and sorted(charges.values()) == [-3] * 2 + [0] * 5 + [1] * 6
    )
    aperture = dict(faces=faces, charges=charges, routes=ROUTES)
    replay = subprocess.check_output(
        ["node", HERE / "check.mjs", collider], input=json.dumps(aperture), text=True
    )
    return dict(**aperture, controls=json.loads(replay))


def geometry(aperture):
    faces = aperture["faces"]
    sites = sorted(map(int, aperture["charges"]))
    q = sp.Matrix([aperture["charges"][str(v)] for v in sites])
    walks = [list(zip(f, f[1:] + f[:1], strict=True)) for f in faces]
    edges = sorted({tuple(sorted(e)) for walk in walks for e in walk})
    D = sp.Matrix([[int(i == a) - int(i == b) for a, b in edges] for i in sites])
    M = sp.Matrix(
        [[int((a, b) in w) - int((b, a) in w) for w in walks] for a, b in edges]
    )
    assert len(edges) == 15 and D * M == sp.zeros(13, 3)
    assert M.T * M == 7 * sp.eye(3) - sp.ones(3)
    assert sum(q) == 0 and q[sites.index(A)] == -3
    # Solve once with a fixed potential zero. All static cuts, including
    # the omitted row, are checked below.
    g = D[:-1, :]
    lift = g.T * (g * g.T).inv()
    fields = {}
    for site in [A, B, C]:
        rho = q.copy()
        rho[sites.index(A)] += 3
        rho[sites.index(site)] -= 3
        e = lift * rho[:-1, :]
        assert D * e == rho and M.T * e == sp.zeros(3, 1)
        fields[site] = e
    return fields, M


def projections(m, t, initial, final):
    # A complete sharp exchange, a field step, and a return on fresh copies.
    def vector(key):
        return sp.Matrix(list(map(sp.Rational, t[key])))

    w = vector("kick")
    assert vector("magnetic") == -m.T * w / 3
    assert vector("residual") == m * vector("magnetic") / 3
    p = m.T * w
    x = sum(p) ** 2 / 12
    y = (p.dot(p) - sum(p) ** 2 / 3) / 7
    assert w + initial - final == m * (m.T * m).inv() * p
    assert (w + initial - final).dot(w + initial - final) == x + y
    return x, y


def step_phase(field):
    # The seam-local electric factor acts on each static field separately.
    # The cross term against a face wave vanishes by the static cut check.
    return prod(cmath.exp(-1j * float(f * f) / 108) for f in field)


def pair(phases, powers, incident, outgoing):
    # Product of <1|D(a)|0>, <0|D(a)|1> and remaining vacuum overlaps.
    # None denotes vacuum. Occupations outside the stated event are not renormalized.
    if incident is not None and incident == outgoing:
        raise ValueError("Same-line events need the diagonal oscillator matrix element")
    a = [sqrt(float(s) / (36 * om)) for s, om in zip(powers, OMEGA, strict=True)]
    amp = exp(-sum(x * x for x in a) / 2)
    if incident is not None:
        amp *= -a[incident]
    if outgoing is not None:
        amp *= a[outgoing]

    def angle(j):
        return 0 if j is None else THETA[j]

    early = amp * phases[1] * cmath.exp(-1j * angle(outgoing)) / 2
    late = amp * phases[0] * cmath.exp(-1j * angle(incident)) / 2
    return abs(early + late) ** 2, abs(early) ** 2 + abs(late) ** 2


def settings(phases, powers, i, j):
    down, marked = pair(phases, powers, i, j)
    up, other = pair(phases, powers, j, i)
    assert abs(marked - other) < 1e-15
    return dict(down=round(down, 15), up=round(up, 15), marked=round(marked, 15))


def read(record, d):
    # The dark copies are useful as controls only.
    k = record["marked"]
    if k <= 0:
        raise ValueError("No timing contrast on this pair of lines")
    x = (record["down"] + record["up"] - 2 * k) / (2 * k * cos(d))
    y = (record["down"] - record["up"]) / (2 * k * sin(d))
    if abs(x * x + y * y - 1) > 1e-8:
        raise ValueError("Not a common phase")
    return 3 * atan2(y, x)


def measure(aperture):
    fields, m = geometry(aperture)
    energy = {v: e.dot(e) / 36 for v, e in fields.items()}
    records = {}
    for label, path, t in zip(
        ("AB", "AC", "BC"), ROUTES, aperture["controls"], strict=True
    ):
        u, v = path[0], path[-1]
        phases = (step_phase(fields[u]), step_phase(fields[v]))
        powers = projections(m, t, fields[u], fields[v])
        r = settings(phases, powers, 1, 0)
        reverse = settings(phases[::-1], powers, 1, 0)
        assert r["up"] == reverse["down"] and r["down"] == reverse["up"]
        records[label] = dict(
            price=str(energy[v] - energy[u]),
            projected_square=list(map(str, powers)),
            light=r,
            opposite_delivery=reverse,
        )
        if label == "AB":
            assert not any(r.values())
            records[label]["vacuum"] = settings(phases, powers, None, None)
            records[label]["one_zero"] = settings(phases, powers, 1, None)
    gap = THETA[1] - THETA[0]
    inferred = [read(records[k]["light"], gap) for k in ["AC", "BC"]]
    held = inferred[0] - inferred[1]
    direct = read(records["AB"]["one_zero"], THETA[1])
    vacuum = records["AB"]["vacuum"]
    assert abs(1 + cos(held / 3) - vacuum["down"] / vacuum["marked"]) < 1e-11
    assert abs(held - direct) < 1e-10
    assert abs(held - float(energy[B] - energy[A])) < 1e-10
    return dict(
        release=l.RELEASE,
        run=l.RUN,
        manifest_sha256=l.MANIFEST,
        index_sha256=l.INDEX,
        block=l.BLOCK,
        lead=79044661257994,
        design_sha256=sha256((HERE / "DESIGN.md").read_bytes()).hexdigest(),
        scope="Calculated joint rates on a supplied three-face aperture, conditional on the negative launch.",
        aperture=aperture,
        static=[str(energy[k]) for k in (A, B, C)],
        omega=[round(x, 12) for x in OMEGA],
        records=records,
        inferred_AC_BC=[round(x, 10) for x in inferred],
        predicted_AB=round(held, 10),
        direct_AB=round(direct, 10),
        rest_energy=None,
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("collider", type=Path)
    p.add_argument("--verify", action="store_true")
    args = p.parse_args()
    if not __debug__:
        raise SystemExit("Use assertions")
    output = HERE / "light.json"
    body = json.dumps(measure(archive(args.collider)), indent=2) + "\n"
    if args.verify:
        assert body == output.read_text()
    else:
        output.write_text(body)
