"""Opposite nonradiating writes at the two ends of one enrolled path."""

import argparse
from fractions import Fraction as F
from hashlib import sha256
from itertools import product
import json
from math import sin
from pathlib import Path

import sympy as sp

from model.candidate_laws.reciprocal_seam.electric import repair_terms
from model.candidate_laws.reciprocal_seam.openwave.row_26.catalogue_source.transfer.support.static import (
    read as static,
)
from ..twins import measure as twins

OUT = Path(__file__).with_name("readings.json")
SOURCE = static.source
R = static.leak.halo.r
SITES = (696, 676, 679, 677)
INDICES = (48693649, 48693629, 48693632, 48693630)


def archive(collider):
    get = R.native(R.ARCHIVE, collider.resolve() / "docs/LSS")
    rows = {}
    for key, k in zip(SITES, INDICES, strict=True):
        x, peers, _, reverse, row, e = get(k)
        assert x == key + R.BASE
        links = []
        for slot, (j, t) in enumerate(zip(peers, reverse, strict=True)):
            y, back, _, r, other, f = get(j)
            assert (back[t], r[t]) == (k, slot)
            guard = row[4 + slot] >> 4
            rank = row[8 + 2 * slot] + 256 * row[9 + 2 * slot]
            assert guard == other[4 + t] >> 4
            assert rank == other[8 + 2 * t] + 256 * other[9 + 2 * t]
            assert bool((row[7] >> slot) & (other[7] >> t) & 1) == (guard != 3)
            if guard != 3:
                assert e[slot] == -f[t]
            links.append([y - R.BASE, guard, rank])
        rows[str(key)] = dict(load=row[0], peer_guard_rank=links)
    return rows


def preparations(geometry, rows):
    links, owners, d, face, stars = geometry
    for i in SITES:
        assert i in stars
        peers = rows[str(i)]["peer_guard_rank"]
        assert {j for j, g, _ in peers if g != 3} == {
            sum(e) - i for e in links if i in e
        }
    seams = [links.index(tuple(sorted(e))) for e in zip(SITES, SITES[1:])]
    assert [sum(abs(v) for v in face[i, :]) for i in seams] == [0, 2, 0]
    # Retain only leaves with a complete star in the registered aperture.
    leaves = {
        i: sum(e) - i
        for i in stars
        for e in links
        if i in e and sum(i in f for f in links) == 1
    }
    close = [
        (i, a, b, j)
        for i, a in leaves.items()
        for j, b in leaves.items()
        if a < b and (a, b) in links
    ]
    assert close == [SITES]
    original = SOURCE.r.fixture()[1]
    start = {i: original.get(i, 0) for i in owners}
    paths, swaps = [], []
    for a, b in [(664, 696), (999, 679)]:
        path = SOURCE.path(a, b, links, range(len(links)))
        paths.append([list(links[k]) for k in path])
        swaps.extend(path + path[-2::-1])
    shift, placed, tags = SOURCE.stroke(start, links, swaps)
    assert (tags[696], tags[679]) == (664, 999)
    assert [placed[i] for i in SITES] == [5, 0, 5, 0]
    assert d * shift == sp.Matrix(
        [SOURCE.Q[placed[i]] - SOURCE.Q[start[i]] for i in owners]
    )
    dx, moved, _ = SOURCE.stroke(placed, links, (seams[0], seams[2]))
    assert [moved[i] for i in SITES] == [0, 5, 0, 5]
    assert (dx[seams[0]], dx[seams[2]]) == (-3, -3)
    assert not any(face.T * dx)
    # Alternative ordinary preparation of the same charges. Remove the two uppers.
    doubles = placed | {696: 6, 679: 6, 688: 0, 968: 0}
    assert sorted(k for k, v in doubles.items() if v == 6) == [679, 696]
    assert [SOURCE.Q[doubles[i]] for i in owners] == [
        SOURCE.Q[placed[i]] for i in owners
    ]
    order = sorted(
        (rank, i, j)
        for i in (696, 679)
        for j, g, rank in rows[str(i)]["peer_guard_rank"]
        if g != 3
    )
    outcomes = []
    for left, right in product((0, 1), repeat=2):
        stocks = doubles.copy()
        active = []
        for rank, i, j in order:
            col = repair_terms(stocks[i], stocks[j])
            if len(col) == 1:
                continue
            active.append((rank, i, j))
            bit = left if i == 696 else right
            hits = [t for t in col if t.flux == bit * 3]
            assert len(hits) == 2 and sum(t.amplitude**2 for t in hits) == F(1, 2)
            stocks[i], stocks[j] = hits[0].left, hits[0].right
        assert active == [(9, 679, 677), (35, 696, 676)]
        assert all(len(repair_terms(stocks[i], stocks[j])) == 1 for i, j in links)
        outcomes.append([stocks[i] for i in SITES])
    return dict(
        leaves=len(leaves),
        before=[SOURCE.Q[placed[696]], -SOURCE.Q[placed[677]]],
        paths=paths,
        setup_exchanges=len(swaps),
        ordinary=outcomes,
        zero_rows=sum(not any(face[i, :]) for i in range(face.rows)),
    )


def twins_test(collider):
    j, obs, b, pre = twins.circuit(collider)
    v = pre * b
    w = j * v
    z = (v + sp.I * w) / sp.sqrt(2)

    def change(x):
        return sp.Matrix(twins.probabilities(obs, j * x)) - sp.Matrix(
            twins.probabilities(obs, x)
        )

    a, c = change(v), change(z)
    assert a == -change(w)
    assert 4 * a - 8 * c == sp.Matrix([0, -1, 1])
    p, q = [twins.probabilities(obs, x)[2] for x in (v, w)]
    variances = [2 * t * (1 - t) / 16 for t in (p, q)]
    # In the signed b,s,m basis both active coin components are retained.
    basis = sp.Matrix.hstack(
        b, sp.sqrt(2) * obs[1] * j * b, sp.sqrt(2) * obs[2] * j * b
    )
    local = basis.T * j * basis
    assert j * basis == basis * local
    pair = sp.kronecker_product(local, local)
    matched = [0, 1, 3, 4, 8]
    leak = pair.extract([2, 5, 6, 7], matched)
    kernel = sp.Matrix.hstack(*leak.nullspace())
    assert kernel.cols == 2 and pair.extract(matched, matched) * kernel == kernel
    return dict(
        forward_change=list(map(str, a)),
        quadrature_change=list(map(str, c)),
        paired_variances=list(map(str, variances)),
        silent_dimension=kernel.cols,
    )


def run(collider=None):
    rows = archive(collider) if collider else json.loads(OUT.read_bytes())["owners"]
    chart = static.chart(collider)
    sources = [static.leak.halo.PARENT, static.leak.halo.HALO, twins.OUT]
    cases = preparations(chart, rows)
    costs = []
    for initial in cases.pop("before"):
        price = F((initial + 3) ** 2 - initial**2, 36)
        costs.append(
            dict(
                before=initial,
                after=initial + 3,
                move_change=str(price),
                moment_midpoint=str(price / 2),
                phase_one=str(-price / 3),
                plus_y=round((1 - sin(float(price / 3))) / 2, 12),
            )
        )
    return dict(
        release=R.RELEASE,
        run=R.RUN,
        manifest_sha256=R.MANIFEST,
        lead=79044661257994,
        base=R.BASE,
        owners=rows,
        sources={p.name: sha256(p.read_bytes()).hexdigest() for p in sources},
        **cases,
        contacts=costs,
        probes=twins_test(collider),
        scope="Prepared bridge comparisons. Physical impulse and support unresolved.",
        lower_price=None,
    )


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--collider", type=Path)
    cli.add_argument("--verify", action="store_true")
    args = cli.parse_args()
    if not __debug__:
        raise SystemExit("Use assertions")
    body = json.dumps(run(args.collider), indent=2) + "\n"
    if args.verify:
        assert OUT.read_text() == body
    else:
        OUT.write_text(body)
