"""Transfer field work through a shared face, leaving only a confined oscillation."""

import argparse
from fractions import Fraction as Q
from hashlib import sha256
import json
from pathlib import Path

from sympy import Matrix, diag, zeros

from model.candidate_laws.reciprocal_seam.openwave.row_28.record_ball.capacitor.echo.read import (
    step,
)
from .. import read as ledger

HERE = Path(__file__).resolve().parent
r = ledger.r
BASE = r.BASE
MIX = ((57, -57, Q(1, 10)), (57, -19, Q(9, 20)), (19, -57, Q(9, 20)))
FACES = (77348, 77458, 77339, 77352, 77347, 77386, 77401)


def chart():
    p = next(
        k for k in r.price.send.m.source_data()[1] if k["ids"][:2] == [77348, 77458]
    )
    assert p["complete"] and [p["ids"][i] for i in (0, 1, 2, 3, 8, 13, 15)] == list(
        FACES
    )
    C = Matrix(
        [
            [int(i == a) - int(i == b) for i in range(len(p["ids"]))]
            for a, b in zip(p["left"], p["right"], strict=True)
        ]
    )
    A = diag(*[Q(n, 6) for n in p["corners"]])
    return p, C, A


def circuits(p, C, owners, extra=()):
    # Split the long face into circuits that can be paid for on their own side.
    edges = [(t[0], t[3]) for t in p["taps"]]
    pairs = {}
    graph = {}
    for k, (i, j) in enumerate(edges):
        for a, b, sign in ((i, j, 1), (j, i, -1)):
            pairs[a, b] = k, sign
            if (a in owners) == (b in owners):
                graph.setdefault(a, set()).add(b)
    assert len(pairs) == len(edges) * 2
    outer = BASE + 1363
    colors = graph[outer]
    assert colors == {BASE + i for i in (1360, 1361, 1362)}
    assert not owners.intersection(colors | {outer})
    # A unit gradient at the exterior star solves Gauss without touching H.
    assert r.CHARGE_THIRDS[5] == -3 and r.CHARGE_THIRDS[1] == 1
    paths = ledger.held.paths
    leads = {
        True: paths(graph, (BASE + 1573, BASE + 1594)),
        False: paths(graph, (BASE + 1362, BASE + 1233)),
    }
    words = []
    basis = []
    for i in (0, 1, 3, 2, 8, 13, 15, *extra):
        local = i in (0, 1, 3)
        col = C[:, i]
        if i == 2:
            col = col + sum(basis, zeros(C.rows, 1))
        basis.append(col)
        darts = {}
        for (a, b), x in zip(edges, col, strict=True):
            if x:
                assert (a in owners) == (b in owners) == local
                if x < 0:
                    a, b = b, a
                assert a not in darts
                darts[a] = b
        lead, u, v = min(
            ((leads[local][a, b], a, b) for a, b in darts.items()),
            key=lambda z: (len(z[0]), z[1]),
        )
        walk = [u, v]
        while walk[-1] != u:
            walk.append(darts[walk[-1]])
            assert len(walk) <= len(darts) + 1
        assert len(walk) == len(darts) + 1
        route = list(zip(walk, walk[1:]))
        word = lead + route + route[-2:0:-1] + lead[::-1]
        assert all((a in owners) == (b in owners) == local for a, b in word)
        # Both control directions return every label, even repeated equal stocks.
        for arm in r.MATCHED:
            for sign in (1, -1):
                stock = {
                    a: (
                        5
                        if a == outer
                        else 1
                        if a in colors or a in arm
                        else 6
                        if a == r.A
                        else 0
                        if a == r.B
                        else 4
                    )
                    for a in graph
                }
                original = stock.copy()
                tags = {a: a for a in graph}
                impulse = zeros(C.rows, 1)
                for a, b in word[::-sign]:
                    swap = r.swap_term(stock[a], stock[b])
                    stock[a], stock[b] = swap.left, swap.right
                    tags[a], tags[b] = tags[b], tags[a]
                    k, orientation = pairs[a, b]
                    impulse[k] += orientation * swap.flux
                assert (
                    impulse == sign * col
                    and all(a == b for a, b in tags.items())
                    and stock == original
                )
        words.append(
            dict(
                face=p["ids"][i],
                inside=local,
                positive_exchanges=[list(w) for w in word[::-1]],
            )
        )
    return Matrix.hstack(*basis), words


def drives(C, A, outside=1):
    a = 27 * C[:, 0] + 26 * C[:, 1] + 24 * C[:, 3]
    b = outside * 38 * C[:, 8]
    d = C[:, 0] - C[:, 1]

    def k(x):
        return C * (A.inv() * (C.T * x))

    assert k(d) == 6 * d
    assert a.dot(b) == 0 and a.dot(k(b)) == outside * 2888
    return (9 * a, k(a) - 18 * a + 9 * b, 9 * a + k(b) - 18 * b, 9 * b), d


def trace(p, C, A, mask, basis, base, d, m, n):
    kicks = (*base[:2], base[2] + m * d, base[3] + n * d)
    coeff = (basis.T * basis).inv() * basis.T * Matrix.hstack(*kicks)
    assert all(x.is_integer for x in coeff) and basis * coeff == Matrix.hstack(*kicks)
    ia = A.inv()
    e = zeros(C.rows, 1)
    flux = zeros(C.cols, 1)
    inner = outer = 0
    crossings = []
    history = []
    share = C[:, 2].multiply_elementwise(mask)
    for t, u in enumerate(kicks):
        # Read the work of each parked block at fixed B. A common initial
        # gradient drops out on each side since every drive there is closed.
        B = ia * flux
        price = (2 * e + u - C * B / 3) / 36
        sub = u.multiply_elementwise(mask)
        inner += sub.dot(price)
        outer += (u - sub).dot(price)
        e += u
        # After the parked operations every excited electric contact is
        # between known faces, so no missing face can get a displacement.
        assert all(
            not x or (i >= 0 and j >= 0)
            for x, i, j in zip(e, p["left"], p["right"], strict=True)
        )
        q = (e.dot(e) + flux.dot(B) - e.dot(C * B) / 3) / 36
        assert q == inner + outer
        history.append(
            dict(
                t=t,
                repetitions=list(map(int, coeff[:, t])),
                inside_to_field=str(inner),
                outside_to_field=str(outer),
                field=str(q),
            )
        )
        if t == 3:
            break
        before = e
        old = share.dot(before) * B[2]
        x, f = step(p, list(map(Q, e)), list(map(Q, flux)))
        e, flux = Matrix(x), Matrix(f)
        assert flux == A * B - C.T * before / 3 and e == before + C * ia * flux / 3
        # Free seam current plus the shared mixed term at the next kick.
        post = e + kicks[t + 1]
        incident = share.dot(before + post)
        magnetic = flux[2] / A[2, 2]
        flux_work = (old + share.dot(before) * magnetic) / 108
        # All nonzero shared taps on the inside face 0 see the same
        # exterior B at the second step. Test it on tap 0 alone.
        if t == 1:
            assert (p["taps"][0][0], p["taps"][0][3]) == (BASE + 1234, BASE + 1569)
            assert 3 * (e[0] - before[0]) / share[0] == magnetic
        crossings.append(
            dict(
                seam_assignment=str(flux_work),
                electric=str(incident),
                magnetic=str(magnetic),
                inward=str(incident * magnetic / 108),
            )
        )
    assert e == (Q(m, 3) + n) * d and flux == -(C.T * d) * m / 3
    assert all(not y or i in (0, 1) for i, y in enumerate(flux))
    assert all(not x or side for x, side in zip(e, mask, strict=True))
    assert sum(Q(j["seam_assignment"]) for j in crossings) == outer
    assert sum(Q(j["inward"]) for j in crossings) == outer and inner + outer == q
    return dict(m=m, n=n, history=history, current=crossings)


def stationary(mix):
    # Coefficients along d for E and along e_0-e_1 for B.
    states = [(m * Q(1, 3) + n, -2 * m, w) for m, n, w in mix]
    assert sum(w for _, _, w in states) == 1

    def cov(rows):
        return tuple(
            sum(w * v[i] * v[j] for *v, w in rows) for i, j in ((0, 0), (0, 1), (1, 1))
        )

    old = cov(states)
    new = cov([(x + (y - 2 * x) / 3, y - 2 * x, w) for x, y, w in states])
    return old, new


def survey(p, C, A):
    """Three electric cuts for the stored work, with an independent blank."""
    _, d = drives(C, A)
    assert d.dot(d) == 12 and (C.T * d).dot(C.T * d) == 72
    rows = []
    for m, n, w in MIX:
        e = (Q(m, 3) + n) * d
        flux = -(C.T * d) * m / 3
        x = []
        for _ in range(3):
            x.append(Q(d.dot(e) / 12))
            e0, f0 = step(p, list(map(Q, e)), list(map(Q, flux)))
            e, flux = Matrix(e0), Matrix(f0)
        assert x[2] == 4 * x[1] / 3 - x[0]
        estimate = (x[0] ** 2 + x[2] ** 2) / 4 + x[1] ** 2 / 18
        assert estimate == 722
        rows.append(dict(ticket=str(w), electric=list(map(str, x)), work=str(estimate)))
    # Each mean square contrasts independent active and blank trials. The
    # projected c5 Gaussian variance 9/(2 sqrt(5)) is less than 21/10.
    # With the ticket fixed, the two conditional signs have identical squares.
    v = Q(21, 10)
    count = 512
    var = (
        max(
            sum(
                c * c * (4 * v * v + 4 * v * Q(u) ** 2)
                for u, c in zip(
                    row["electric"], (Q(1, 4), Q(1, 18), Q(1, 4)), strict=True
                )
            )
            for row in rows
        )
        / count
    )
    assert var / 36**2 < Q(1, 100)
    return dict(
        tickets=rows,
        copies_per_wait_per_arm=count,
        variance_upper=str(var),
        radius=36,
        tail_upper=str(var / 36**2),
    )


def run(full=False):
    raw = (ledger.HERE / "readings.json").read_bytes()
    parent = json.loads(raw)
    if full:
        assert ledger.run(True) == parent
    owners = set(parent["cut"]["owners"])
    p, C, A = chart()
    mask = Matrix([int({t[0], t[3]} <= owners) for t in p["taps"]])
    # The seventeenth seam 1242–1243 has no circuit, so no impulse.
    g, _ = ledger.held.gradients()
    assert {e for e, v in g.items() if v} - {
        tuple(sorted((t[0], t[3]))) for t in p["taps"]
    } == {(BASE + 1242, BASE + 1243)}
    assert (
        sum(mask) == 16
        and sum(abs(x) for x in C[:, 2].multiply_elementwise(mask)) == 14
    )
    basis, words = circuits(p, C, owners)

    def play(sign, m, n):
        base, d = drives(C, A, sign)
        return trace(p, C, A, mask, basis, base, d, m, n)

    rows = []
    for m, n, w in MIX:
        path = play(1, m, n)
        last = path["history"][-1]
        assert (
            last["inside_to_field"] == "0"
            and last["outside_to_field"] == last["field"] == "722"
        )
        rows.append(dict(weight=str(w), **path))
    controls = []
    for s, m, n in ((0, 57, -57), (-1, 57, -57), (1, 0, 0), (0, 0, 0)):
        path = play(s, m, n)
        controls.append(dict(exterior_sign=s, m=m, n=n, **path["history"][-1]))
    cov, check = stationary(MIX)
    x, z, y = cov
    assert cov == check and (12 * x + 2 * y - 4 * z) / 36 == 722
    assert (x, z, y) == (Q(6498, 5), Q(6498, 5), Q(38988, 5))
    return dict(
        release=parent["release"],
        run=parent["run"],
        manifest_sha256=parent["manifest_sha256"],
        survey=survey(p, C, A),
        ledger_sha256=sha256(raw).hexdigest(),
        circuits=words,
        paths=rows,
        controls=controls,
        second_moments=list(map(str, cov)),
    )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("assertions required")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--full", action="store_true")
    parser.add_argument("--verify", action="store_true")
    opts = parser.parse_args()
    result = run(opts.full)
    if opts.verify:
        assert result == json.loads((HERE / "readings.json").read_text())
        print("Verified the incoming work, seven circuits and stationary storage.")
    else:
        print(json.dumps(result, indent=2))
