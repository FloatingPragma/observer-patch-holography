"""Predict signed axes and the first certified wait at each three-birth pair."""

from fractions import Fraction as Q
from itertools import combinations, product
from argparse import ArgumentParser
from pathlib import Path
import json
import numpy as np
import sympy as sp
from . import measure as m
from ..released_memory import measure as history

from ...check_readings import check

TOL = {k: 20 for k in "products mean no_message no_mixed observed".split()}


HERE = Path(__file__).parent
OUT = HERE / "native.json"
CAP = Q(1, 25)
LIMIT = 262145
PI = Q(314159265358979323846, 10**20)
ERR = Q(1, 10**20)
U = m.U


def lower(x):
    return int((x * U) // 1)


def power_cert(C, corners, idx):
    pivots, records = history.chart_bounds(C, corners, idx)
    X = sp.Matrix(C.tolist())
    Xs = X[idx, :]
    H = X.T * X
    A = sp.diag(*list(sp.Matrix(corners.tolist()) / 6))
    E = sp.eye(A.rows)
    T = A.inv() * H
    Z = E - T * (E - T / 36) / 4
    v = (H + sp.ones(A.rows)).inv() * Xs.T
    r = Xs * v
    a = sp.Rational(1)
    S = sp.zeros(3)
    terms = 24
    for j in range(terms):
        S += a * (Xs * v)
        a *= sp.Rational(2 * j + 1, 2 * j + 2)
        v = Z * v
    bound = sp.Rational(109, 144)
    tail = bound**terms / (1 - bound)
    cert = []
    for i in range(3):
        assert Q(r[i, i]) == Q(records[i][0])
        lo, hi = [Q((S[i, i] + sign * tail * r[i, i]) / 8) for sign in [-1, 1]]
        assert 0 < lo < hi < CAP
        cert.append([lower(lo), -lower(-hi)])
    return dict(pivots=pivots, terms=terms, intervals=cert)


def angular_floor(theta, turn):
    wrap = turn - 2 * round((theta + turn * PI) / (2 * PI))
    return abs(theta + wrap * PI) + abs(wrap) * ERR


def signed_prices(G, i, j, k, n, r, cap):
    cohorts = []
    for y in range(2):
        q = Q(0)
        for z in range(2):
            theta = -n * (G[i][i] + 2 * y * G[i][j] + 2 * z * G[i][k]) / 12
            delta = angular_floor(theta, Q(r - 1 + 2 * y, 2)) + (
                cap + Q(n, 12 * 10**8)
            ) * (1 + 2 * y + 2 * z)
            c = max(Q(-1), 1 - delta**2 / 2)
            q += min(c, (1 - 2 * cap) * c) / 2
        cohorts.append(q)
    return sum(cohorts) / 2, min(cohorts)


def schedule(G, i, j, cap=CAP):
    k = 3 - i - j
    best = None
    first = None
    for level in range(LIMIT):
        rate = (2 * level + 1) * 6 / abs(G[i][j])
        n = round(rate * PI)
        assert n == round(rate * (PI + ERR))
        if n > LIMIT:
            break
        banks = [
            [signed_prices(G, a, b, k, n, r, cap) for r in range(4)]
            for a, b in [(i, j), (j, i)]
        ]

        def score(pair):
            (f, g), (h, v) = [bank[r] for bank, r in zip(banks, pair)]
            return min(f + v, h + g) / 2

        settings = max(product(range(4), repeat=2), key=score)
        bound = score(settings)
        row = dict(
            half=level * 2 + 1, age=n, axes=list(settings), bound=max(0, lower(bound))
        )
        if not level:
            first = row
        if bound > Q(4, 5):
            return dict(
                positions=[i, j, k], first=first, earlier_best=best, selected=row
            )
        if best is None or row["bound"] > best["bound"]:
            best = row
    return dict(positions=[i, j, k], first=first, earlier_best=best, selected=None)


def detect(row, positions, W, G, f):
    n = row["age"]
    i, j, k = positions
    bits = np.array(list(product(range(2), repeat=3)))
    addresses = bits[:, [i, j]]
    # Put spectator last for a direct partial trace.
    order = 4 * addresses[:, 0] + 2 * addresses[:, 1] + bits[:, k]
    bits = bits[order.argsort()]
    A = bits @ W
    residual = A * (f.phase**n - 1)
    overlap = residual @ residual.conj().T
    assert np.max(abs(overlap.imag)) < 1e-10
    loss = np.diag(overlap).real
    base = (bits[:, [i, j]] @ row["axes"]) * np.pi / 2 + np.sum(
        (A.conj() * residual).imag, axis=1
    )

    def channel(prices):
        phi = base - n * np.sum((bits @ prices) * bits, axis=1) / 12
        b = 1j * phi - loss / 2
        gram = np.exp(b[:, None] + b.conj()[None, :] + overlap)
        return np.trace(gram.reshape(4, 2, 4, 2), axis1=1, axis2=3) / 2

    active = channel(G)
    control = channel(np.diag(np.diag(G)))
    res = []
    for perm in ([0, 1, 2, 3], [0, 2, 1, 3]):
        H = active[np.ix_(perm, perm)]
        out = m.metrics(H, 1)
        P = m.joint(H / 4, m.Y, m.Z)
        R = m.joint(H / 4, m.Z, m.Y)
        actual = max(0, (m.PARITY @ (P + R) - abs(m.OUT @ R)) / 2)
        assert abs(actual * U - out["two"]) < 2 and actual * U >= row["bound"]
        missing = m.transfer(H, 1, False)
        assert np.max(abs(missing[:, 1:3])) < 1e-10
        res.append(
            dict(
                products=[m.pp(P), m.pp(R)],
                observed=out["two"],
                mean=out["mean"],
                no_message=m.pp((np.trace(missing) / 2 + 1) / 3),
                no_mixed=m.metrics(control[np.ix_(perm, perm)], 1)["mean"],
            )
        )
    return res


def run(mounted=False):
    pilot = HERE / "calibration.json"
    data = json.loads(pilot.read_bytes())
    t, c, A, _, sites, archive = m.src.chart(1, mounted)
    assert archive == data["archive_sha256"] and list(sites.values()) == [1, 1, 1]
    idx = [t.seams.index(e) for e in sites]
    assert idx == data["indices"]
    assert data["prior_sha256"] == m.src.digest(m.FILE)
    assert Q(data["price_error"], data["unit"]) == Q(1, 10**8)
    G = [[Q(x, data["unit"]) for x in row] for row in data["G"]]
    assert all(
        abs(G[i][i] - 2 * Q(data["h"][i], data["unit"])) < Q(1, 10**8) for i in range(3)
    )
    rough = [schedule(G, i, j) for i, j in combinations(range(3), 2)]
    assert [r["selected"] is not None for r in rough] == [True, False, True]
    C = c.toarray()
    assert np.array_equal(C, C.astype(int))
    corners = np.rint(A * 6).astype(int)
    assert np.array_equal(A, corners / 6)
    cert = power_cert(C.astype(int), corners, idx)
    assert all(hi < 37 * U // 1000 for lo, hi in cert["intervals"])
    refined = [schedule(G, i, j, Q(37, 1000)) for i, j in combinations(range(3), 2)]
    assert all(row["selected"]["axes"] == [2, 1] for row in refined)

    # Only now recover the exact prices and run the independent optical replay.
    D = np.zeros((3, 80), int)
    for a, (u, v) in enumerate(sites):
        D[a, u], D[a, v] = 1, -1
    meter = m.Meter(m.nx.Graph(t.seams))
    exact = np.array(
        [[Q(x, meter.den) for x in row] for row in (D @ meter.exact @ D.T).tolist()]
    )
    assert abs(exact - np.array(G)).max() < Q(1, 10**8)
    f = m.prior.m.clock.local.Field(C, A, t.seams, 1)
    W = 3 * f.write[:, idx].T
    for (lo, hi), w in zip(cert["intervals"], W):
        assert lo < np.vdot(w, w).real * U < hi
    for row, previous in zip(refined, rough):
        for name in ("first", "selected"):
            row[name]["reports"] = detect(
                row[name], row["positions"], W, exact.astype(float), f
            )
        old = previous["selected"] or previous["earlier_best"]
        old["reports"] = detect(old, row["positions"], W, exact.astype(float), f)
    return dict(
        release=data["release"],
        manifest_sha256=data["manifest_sha256"],
        archive_sha256=archive,
        design_sha256=m.src.digest(HERE / "NATIVE_DESIGN.md"),
        calibration_sha256=m.src.digest(pilot),
        unit=U,
        limit=LIMIT,
        cert=cert,
        original=rough,
        refined=refined,
    )


if __name__ == "__main__":
    p = ArgumentParser(description=__doc__)
    p.add_argument("--mounted", action="store_true")
    p.add_argument("--write", action="store_true")
    args = p.parse_args()
    result = run(args.mounted)
    if args.write:
        OUT.write_text(json.dumps(result, indent=2) + "\n")
    check(result, json.loads(OUT.read_bytes()), TOL)
    for row in result["refined"]:
        for key in ("first", "selected"):
            s = row[key]
            print(
                s["age"],
                s["axes"],
                s["bound"],
                [
                    [y[k] for k in ("observed", "mean", "no_message", "no_mixed")]
                    for y in s["reports"]
                ],
            )
