"""Resolve the field bound and test a price reference on one moving neutral."""

from fractions import Fraction as F
from hashlib import sha256
from pathlib import Path
import sys
import json
import networkx as nx
import numpy as np
import sympy as sp

from ....coupled import electric_audit as audit
from ...row_13.mobile_partner import measure as mobile
from ..partner_reference import study as prior
from ..partner_reference.study import rnd

HERE = Path(__file__).resolve().parent
ROUTE = [40, 43, 41, 58, 59, 57]
Z = F(9, 50)
XYZ = np.array([[[0, 1], [1, 0]], [[0, -1j], [1j, 0]], [[1, 0], [0, -1]]])


def region(D, m, R, q):
    d = D[R]
    inv = np.array(sp.Matrix(d @ d.T).inv().tolist(), object)
    v = d.T @ (np.vectorize(F, otypes=[object])(inv) @ q[R])
    return v, v @ v / 18


def compare(D, m, w, rows):
    n, p = [np.zeros(len(D), object) for _ in range(2)]
    for k, q in enumerate((n, p)):
        cols, low = mobile.cfg(mobile.FINISH, 2 + k)
        q[list(cols)] = 1
        q[list(low)] = -3
        assert prior.cost(m, q) == F(rows[6 + k]["price"])
    R = [w, 73, 75, 56, 48, 52, 53, 54, 55]
    graph = m.graph.subgraph(set(m.graph) - set(R))
    reachable = sorted(nx.node_connected_component(graph, 40))
    hidden = sorted(set(graph) - set(reachable))
    a, N = region(D, m, R, n)
    b, P = region(D, m, R, p)
    aug, cap = region(D, m, R + hidden, p)
    assert cap >= P and (aug @ b == b @ b) and a @ a == 18 * N
    prices = {}
    basis = []
    mix = 0
    for i in reachable:
        q = p.copy()
        q[40] += 3
        q[i] -= 3
        v = prior.gradient(D, m, q)
        prices[i] = prior.cost(m, q)
        assert v @ aug == aug @ aug and v @ v == 18 * prices[i]
        weight = -(D[i] @ aug) / 3
        if weight:
            basis.append((i, weight))
            mix = mix + weight * v
    assert (mix == aug).all() and sum(wt for _, wt in basis) == 1
    ds = [[prior.d2(m, i, j) for i, _ in basis] for j, _ in basis]
    assert cap == sum(wt * prices[i] for i, wt in basis) - sum(
        ds[i][j] * left * r / 2
        for i, (_, left) in enumerate(basis)
        for j, (_, r) in enumerate(basis)
    )

    def margin(i):
        return N - (prices[40] + prices[i]) / 2 + prior.d2(m, 40, i) / 4

    hits = sorted(
        [nx.shortest_path_length(graph, 40, i), i] for i in reachable if margin(i) > 0
    )
    assert hits[0][0] == len(ROUTE) - 1 and all(
        graph.has_edge(i, j) for i, j in zip(ROUTE, ROUTE[1:])
    )
    assert margin(57) > 0 > margin(44)
    assert N < cap + Z < min(prices.values())
    assert hidden == [72]
    prices[72] = prior.cost(
        m, p + 3 * (np.eye(len(p), dtype=int)[40] - np.eye(len(p), dtype=int)[72])
    )
    weights = [(i, -v / 3) for i, v in enumerate(D @ b) if i not in R and v]
    assert (
        sum(y for _, y in weights) == 1
        and sum(y * prices[i] for i, y in weights)
        - sum(y * z * prior.d2(m, i, j) / 2 for i, y in weights for j, z in weights)
        == P
    )
    assert min(prices.values()) > cap + Z > N > P + F(17, 100)
    return dict(
        site=w,
        restored=[[i, rnd(y), rnd(prices[i])] for i, y in weights],
        restored_gap=rnd(N - P),
        hidden=hidden,
        reachable=len(reachable),
        passing=hits,
        neutral=rnd(N),
        positive=rnd(P),
        cap=rnd(cap),
        sharp=rnd(N - cap),
        full=rnd(prior.cost(m, n)),
        first=rnd(prices[40]),
        end=rnd(prices[57]),
        least=rnd(min(prices.values())),
        lower=rnd(margin(57)),
        failed=rnd(margin(44)),
        support=[[i, rnd(wt), rnd(prices[i])] for i, wt in basis],
        d2=[list(map(rnd, line)) for line in ds],
    )


def bridge(t, m, f):
    # Keep the same colour at 54 after the three exchanges.
    writes = []
    for tip in (4, 5):
        launch = [0] * 80
        launch[40] = tip
        launch[54] = 1
        codes = launch.copy()
        receipt = []
        pairs = [*zip(ROUTE, ROUTE[1:]), (57, 54), (54, 72), (57, 54)]
        for i, j in pairs:
            term = prior.swap_term(codes[i], codes[j])
            receipt.append(term.flux)
            codes[i], codes[j] = term.left, term.right
        launch[40], launch[72] = 0, tip
        assert launch == codes
        writes.append(receipt)
    assert np.array_equal(np.subtract(*writes[::-1]), [3] * 7 + [0])
    d = prior.detect(t, f, ROUTE + [54, 72])
    assert abs(d["inferred"] - float(prior.d2(m, 40, 72))) < 1e-9
    return dict(writes=writes, response=d)


def lift(W):
    out = np.eye(6, dtype=complex)
    for b in (1, 2):
        out[np.ix_([b, b + 2], [b, b + 2])] = W
    return out


def fringe(W, z, bank):
    U = lift(W)
    gap = np.array([2 - z * i + bank * (1 - b) for i in range(2) for b in range(3)])
    vals = []
    for sign in (1, -1):
        phases = np.exp(-1j * gap / 6 + 1j * sign * np.pi / 2 * np.repeat([0, 1], 3))
        v = U.conj().T @ (phases * U[:, 1])
        vals.append(rnd(np.linalg.norm(v[3:]) ** 2))
    return vals


def terminal():
    charts, pulses = audit.operator_state_tables()
    blades = np.array([np.array(b.evalf(), complex) for _, b in audit.probe_blades()])
    effects = np.array([np.kron(a, b) for a in XYZ for b in XYZ])
    held = weak = 0
    error = 0
    for chart in charts:
        raw = pulses @ chart
        for U in (raw, chart.conj().T @ raw):
            same = U.copy()
            same[:, 3, 4] = same[:, 4, 3] = 0
            x = np.trace(same, axis1=1, axis2=2)
            pred = (
                0.5
                + (x.conj()[:, None] * np.einsum("bij,tji->tb", blades, same)).imag / 25
            )
            held += pred.size
            error = max(error, np.max(abs(pred - audit.held_pointers(U, blades))))
            V = U[:, 3:, 3:] @ np.array([[0, 1], [-1, 0]])
            spin = np.zeros((len(V), 3, 3))
            spin[:, 2, :] = np.einsum(
                "tki,aij,tkj,k->ta", V.conj(), XYZ, V, [0.5, -0.5]
            ).real
            for shared in (True, False):
                if not shared:
                    spin[:, 2, :2] = 0
                for direction in (True, False):
                    target = audit.weak_pointers(U, effects, direction, shared)
                    error = max(error, np.max(abs(spin - target)))
                    weak += spin.size
    assert error < 1e-12
    W = pulses[3, 3:, 3:]
    t = abs(W[1, 0]) ** 2
    v = audit.weak_pointers(pulses[3:4], effects, True, True)[0, 2, 1]
    assert abs(v) > 0.42
    return dict(
        held=held,
        weak=weak,
        tolerance=1e-12,
        shared_zy=rnd(v),
        distinct_zy=0,
        transition=rnd(t),
        baseline=fringe(W, 0, 0),
        tracking=fringe(W, float(Z), float(Z)),
        fixed=fringe(W, float(Z), 0),
    )


def run(mounted=False):
    t, m, D, f, archive = prior.chart(mounted)
    raw = (prior.HERE / "result.json").read_bytes()
    old = json.loads(raw)
    rows = (mobile.HERE / "result.json").read_bytes()
    assert (
        archive == old["archive_sha256"]
        and old["manifest_sha256"] == prior.src.prior.loc.src.PINS[0]
    )
    assert mobile.FINISH == (34, 73, 75, 40)
    readings = [
        compare(D, m, w, json.loads(rows)["global_test"]["rows"]) for w in (34, 35)
    ]
    d = prior.detect(t, f, ROUTE)
    assert abs(d["inferred"] - float(prior.d2(m, 40, 57))) < 1e-9
    return dict(
        release=old["release"],
        archive_sha256=archive,
        manifest_sha256=old["manifest_sha256"],
        seed=old["seed"],
        prior_sha256=sha256(raw).hexdigest(),
        mobile_sha256=sha256(rows).hexdigest(),
        route=ROUTE,
        bridge=bridge(t, m, f),
        response=d,
        readings=readings,
        offset=rnd(Z),
        terminal=terminal(),
    )


if __name__ == "__main__":
    serial = json.dumps(run("--mounted" in sys.argv), indent=2) + "\n"
    path = HERE / "result.json"
    if "--write" in sys.argv:
        path.write_text(serial)
    assert serial == path.read_text()
    print("Replayed stock price controls.")
