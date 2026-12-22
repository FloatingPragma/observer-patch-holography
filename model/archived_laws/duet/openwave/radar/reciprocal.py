"""First returns at 0. Backward effects in score coordinates vs forward certified bounds."""

import json
from pathlib import Path
import sys

import numpy as np

from ... import candidate as law
from ...receipts import same
from ..flight.read import GRAPH, meter, turn
from . import bounds, cone, generate, locate, thermal

OUT = Path(__file__).with_suffix(".json")
PORTS = list(thermal.PORTS)
WEIGHT = 2 * generate.P * generate.Q
ROWS = np.array(PORTS) - 1
IDENTITY = np.eye(9)
PRIOR = np.diag(np.exp(-law.BETA * np.array([0, 1, 1.0])))
PRIOR /= PRIOR.trace()


def pull(u):
    """Map a row-major vector of entries of X to those of u† X u."""
    return np.kron(u.conj().T, u.T)


def block(i):
    return slice((i - 1) * 9, i * 9)


def build(b, mode):
    if (
        mode not in ("native", "zero", "reverse", "no_turn")
        or b in PORTS + [0]
        or not 0 < b < 20
    ):
        raise ValueError("Unknown control or inadmissible triplet location")
    n = 19 * 9
    system = np.zeros((n, n), complex)
    hits = np.zeros((n, 3), complex)
    marks = {k: np.zeros_like(system) for k in ("ready", "questions")}
    shared = 25 * sum(b in f and 0 in f for f in GRAPH.face_homes)
    for i in range(1, 20):
        q = block(i)
        upper = np.full(20, generate.P)
        upper[i] = generate.Q
        upper[b] = 1  # b contributes the entire ready map below
        r = meter(6 + (b == i), True)[:3]
        if mode == "zero":
            r = abs(r)
        if mode == "reverse":
            r = r.conj()
        ready = pull(np.diag(r))
        wait = pull(np.diag(meter(6 + (b == i), False)[:3]))
        passive = ready + wait - IDENTITY
        system[q, q] -= 165 * passive
        for edge, port in zip(GRAPH.mesh.pair, GRAPH.mesh.port, strict=True):
            if b in edge and mode != "no_turn":
                h = sum(edge) - b
                for sign in [-1, 1]:
                    u = turn(int(port), sign)[:3, :3]
                    system[q, q] += 13 * upper[h] * ready @ (IDENTITY - pull(u))
            if i not in edge:
                continue
            j = sum(edge) - i
            crossing = 2 * upper[i] * upper[j] * (ready if b in edge else IDENTITY)
            system[q, q] += crossing
            if j == 0:
                hits[q, PORTS.index(i)] = crossing @ np.eye(3).ravel()
            else:
                system[q, block(j)] -= crossing
        for k, factor in (("questions", 1), ("ready", generate.P)):
            marks[k][q, q] = factor * (165 * IDENTITY + shared * passive)
            if i in PORTS:
                marks[k][q, q] -= WEIGHT * IDENTITY
    return system, hits, marks


def observe(x):
    m = np.einsum("b,abc->ac", PRIOR.ravel(), x.reshape(19, 9, 3)[ROWS])
    assert (abs(m.imag) < 1e-13 * np.maximum(1, abs(m.real))).all()
    return m.real


def solve(b, mode="native"):
    A, H, marks = build(b, mode)
    inv = np.linalg.inv(A)
    V = inv @ H
    P = observe(V)
    np.testing.assert_allclose(P.sum(axis=0), 1, rtol=0, atol=4e-13)
    np.testing.assert_allclose(P.sum(axis=1), 1, rtol=0, atol=4e-13)
    result = {}
    for name, M in marks.items():
        W = inv @ (H + M @ V)
        Z = W + 2 * inv @ (M @ W)
        result[name] = np.array([P, observe(W), observe(Z)])
        rate = generate.P if name == "ready" else 1
        np.testing.assert_allclose(
            observe(W).sum() / 3, 19 * 165 * rate / (3 * WEIGHT), rtol=0, atol=8e-10
        )
    # Count quiet questions at 0 with the incoming spare visible at r.
    # Each r contributes 26 slots, leaves the triplet unchanged and never moves it.
    K = sum(observe(inv[:, block(r)] @ (WEIGHT * V[block(r)])) for r in PORTS)
    difference = result["ready"][1] - generate.P * result["questions"][1]
    np.testing.assert_allclose(
        difference, (1 - generate.P) * (P - K), rtol=0, atol=2e-12
    )
    result["scaled_visits"] = K
    return result


def match(x, y, indices=(0, 1, 2), transpose=True):
    for key, a in x.items():
        other = y[key][..., list(indices), :][..., :, list(indices)]
        np.testing.assert_allclose(
            a.swapaxes(-1, -2) if transpose else a, other, atol=2e-14, rtol=1e-12
        )


def relocate(b, target, exchange):
    """Recover the rotation from the contact map, then inspect only the three axes at b."""
    A = (thermal.lottery() == 2).astype(int)
    distances = cone.distances(A)
    label = list(map(tuple, distances[:, PORTS]))
    assert len(set(label)) == 20
    axes = {
        frozenset(e): int(p)
        for e, p in zip(GRAPH.mesh.pair, GRAPH.mesh.port, strict=True)
    }
    for ports in ((6, 4, 1), (4, 6, 1), (6, 1, 4)):
        g = [label.index(row) for row in map(tuple, distances[:, ports])]
        if g[b] != target:
            continue
        np.testing.assert_array_equal(A, A[g][:, g])
        change = {
            axes[frozenset((b, j))]: axes[frozenset((g[b], g[j]))]
            for j in np.flatnonzero(A[b])
        }
        assert change == ({0: 5, 1: 1, 5: 0} if exchange else {0: 0, 1: 1, 5: 5})
        assert g[0] == 0
        return [PORTS.index(g[i]) for i in PORTS]
    raise AssertionError("Missing contact permutation")


def collect():
    if not __debug__:
        raise RuntimeError("Enable assertions")
    thermal.verify()
    certified = bounds.certify()
    locations = locate.compare(certified)
    data = {b: solve(b) for b in map(int, certified)}
    for b, results in data.items():
        obs = certified[str(b)]["locator"]
        P, R, _ = results["ready"]
        np.testing.assert_allclose(
            P.diagonal(), np.array(obs["same"], float), rtol=0, atol=2e-13
        )
        np.testing.assert_allclose(
            R.sum(axis=1), np.array(obs["ticks"], float), rtol=0, atol=8e-10
        )
        if b not in thermal.SITES:
            continue
        Q = results["questions"][1]
        gap = R - generate.P * Q - (1 - generate.P) * (P - P @ P)
        for k, v, tolerance in [
            ("direction", P[0, 1] - P[1, 0], 4e-15),
            ("questions", Q[0, 1] - Q[1, 0], 5e-11),
            ("memory", gap[0, 0], 2e-12),
        ]:
            assert abs(v - float(certified[str(b)][k][0])) < tolerance
        match(results, solve(b, "reverse"))
        for mode in ("zero", "no_turn"):
            control = solve(b, mode)
            match(control, control)
    maps = {}
    for b, t, exchange in ((2, 15, True), (2, 7, False), (9, 10, True), (13, 13, True)):
        order = relocate(b, t, exchange)
        match(data[b], data[t], order, exchange)
        maps[f"{b}_{t}"] = [PORTS[i] for i in order]
    return dict(
        certified=certified,
        location=locations,
        port_maps=maps,
        moments={
            str(b): {k: x.tolist() for k, x in data[b].items()} for b in thermal.SITES
        },
    )


def verify():
    result = collect()
    if not same(result, json.loads(OUT.read_text())):
        raise ValueError("First-return or location result changed")
    return result


if __name__ == "__main__":
    if sys.argv[1:] == ["--write"]:
        OUT.write_text(json.dumps(collect(), indent=2) + "\n")
    else:
        print(verify()["location"])
