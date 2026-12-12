"""Bridge contact spectroscopy and a second visitor's actual exchange prices."""

from hashlib import sha256
from pathlib import Path
from math import comb
import json
import argparse
import numpy as np

from ....electric import CHARGE_THIRDS as Q, repair_terms, swap_term

HERE = Path(__file__).resolve().parent
NAME = "level3-seed2026120113.npz"
ARCHIVE = HERE.parents[2] / "runs" / NAME
MANIFEST = Path(
    "/Volumes/My Passport/OPH Universes/Reciprocal Seam/20261203-electric-seams-v1/observations/level3/manifest.json"
)
HASH = "3d219cfc680b34b9ac5a66d3b6e870b5d0a23f1e7370322791dee0dac3801135"
UNIT = 10**13


def digest(p):
    return sha256(p.read_bytes()).hexdigest()


def contacts():
    import networkx as nx

    with np.load(ARCHIVE, allow_pickle=False) as data:
        links = data["neighbors"]
        r = data["primary_rows"]
        rank = np.ascontiguousarray(r[:, 8:14]).view("<u2")
        graph = nx.Graph(
            (int(i), int(links[i, j]))
            for i, j in zip(*np.where((rank > 0) & (rank < 65535)))
        )
        assert rank.shape == links.shape
        for i in range(len(links)):
            for j in range(3):
                assert graph.has_edge(i, int(links[i, j])) == (r[i, 4 + j] >> 4 != 3)
        for a, b in nx.bridges(graph):
            if not (
                r[a, 2] == r[b, 2] == 2
                and links[a, r[a, 3]] == b
                and links[b, r[b, 3]] == a
            ):
                continue
            for x, y in [(a, b), (b, a)]:
                inner = sorted(set(graph[x]) - {y})
                outer = sorted(set(graph[y]) - {x})
                if len(inner) == len(outer) == 2 and all(
                    graph.degree(z) == 1 for z in inner
                ):
                    assert {r[x, 0], r[y, 0]} == {0, 2}
                    pool = sorted(
                        nx.node_connected_component(graph, x) - {x, y, *inner, *outer}
                    )
                    yield x, y, inner, outer, int(r[x, 0]) * 3, pool


def operations(left, inside):
    # Slots A-out, B-out, outside target, inside target, A-in, B-in.
    src = sorted(repair_terms(left, 6 - left), key=lambda t: (t.collar, abs(t.flux)))
    words = [(left, 6 - left)] + [(z.left, z.right) for z in src[:2]]
    assert [(z.left, z.right) for z in src[2:]] == words[1:]
    assert [z.amplitude for z in src[:2]] == [z.amplitude for z in src[2:]]
    a = np.array([0] + [float(z.amplitude) * np.sqrt(2) for z in src[:2]])
    assert abs(a @ a - 1) < 1e-12
    b = 1 if inside != 1 else 5
    arr = []
    balanced = []
    for tag in [0, 1, 5]:
        debt = -sum(Q[t] for t in (tag, b, left, 6 - left, inside))
        extra = (
            [1] * (debt % 3) + [5] * max(0, -(debt // 3)) if debt < 0 else [1] * debt
        )
        assert sum(Q[t] for t in extra) == debt
        balanced.append(extra)
        row = []
        for u, v in words:
            s = [tag, b, v, u, 0, inside]
            before = s.copy()
            flux = Q[u] + Q[inside]

            def move(i, j):
                nonlocal flux
                direct = (i, j) == (3, 2)
                step = swap_term(s[i], s[j], flux if direct else 0)
                s[i], s[j] = step.left, step.right
                if direct:
                    flux = step.flux

            def writer():
                for i, j in [(0, 2), (3, 2), (3, 4), (3, 2), (0, 2)]:
                    move(i, j)

            def price():
                move(1, 2)
                move(5, 3)
                old = flux
                move(3, 2)
                value = (flux**2 - old**2) / 18
                move(3, 2)
                move(5, 3)
                move(1, 2)
                return value

            plain = price()
            assert s == before
            writer()
            assert s == [0, b, v, u, tag, inside] and flux == Q[u] + Q[inside] + Q[tag]
            joint = price()
            row.append([flux, plain, joint])
            writer()
            assert s == before and flux == Q[u] + Q[inside]
        arr.append(row)
    return np.array(arr), a, balanced


def clicks(x):
    return np.rint(np.asarray(x) * UNIT).astype(np.int64).tolist()


def trial(op, a, dwell, other):
    J = np.eye(3) - np.outer(np.eye(3)[0] - a, np.eye(3)[0] - a)
    if other == "echo":
        J = 2 * (np.outer(a, a) + np.diag([1, 0, 0])) + J - 2 * np.eye(3)
    assert max(abs(J[:, 0] - a)) < 1e-12
    F = op[:, :, 0]
    divisor = 216 if other == "action" else 108
    D = np.diag(np.exp(-1j * F[0] ** 2 / divisor))
    tilt = clicks(
        [abs((J @ np.diag([1, 1, phase]) @ D @ a)[0]) ** 2 for phase in (1, 1j)]
    )
    U = J @ np.linalg.matrix_power(D, dwell)
    assert np.max(abs(U.conj().T @ U - np.eye(3))) < 1e-12
    z = np.eye(3)[2]
    loc = []
    for _ in range(33):
        loc.append(1 - abs(z[2]) ** 2)
        z = U @ z
    p1, p2 = np.array(clicks(loc[1:3])) / UNIT
    cosine = p2 / (2 * p1) - 1
    t = 1 / (2 - 2 * cosine)
    weights = [t, 1 - 2 * t, t]
    assert min(weights) > 0
    rho = np.zeros((3, 3), complex)
    for wt in weights:
        rho += wt * np.outer(a, a.conj())
        a = U @ a

    def probs(v):
        return np.diag(v).real

    def apply(V, v):
        return V @ v @ V.conj().T

    def at_age(v, idle=False):
        base = probs(v)
        scale = []
        for phase in (-1j, 1j):
            scale.append(probs(apply(U @ np.diag([1, 1, phase]), v))[2])
        prices = []
        outcomes = []
        for k in range(3):
            out = [base @ op[k, :, 2]]
            phase = np.exp(-1j * (F[k] ** 2 - F[0] ** 2) / divisor)
            w = apply(np.diag(phase), v)
            for _ in range(96):
                w = apply(np.linalg.matrix_power(D, dwell) if idle else U, w)
                out.append(probs(w) @ op[k, :, 1])
            prices.append(clicks(out))
            outcomes.append(clicks(probs(w)))
        return dict(
            scale=clicks(scale), charges=clicks(base), closing=outcomes, prices=prices
        )

    moved = np.linalg.matrix_power(U, 7)
    return dict(
        jump=clicks(loc[1:4]),
        mean_jump=clicks(sum(comb(32, j) * p for j, p in enumerate(loc)) / 2**32),
        tilt=tilt,
        base=at_age(rho),
        late=at_age(apply(moved, rho)),
        idle=at_age(rho, True)["prices"],
    )


def run(check):
    if check:
        assert digest(MANIFEST) == HASH
        manifest = json.loads(MANIFEST.read_bytes())
        assert manifest["release"] == "20261203-electric-seams-v1"
        assert manifest["files"]["level3/" + NAME]["sha256"] == digest(ARCHIVE)
    rows = []
    for x, y, inner, outer, left, pool in contacts():
        for inside in (0, 1, 5):
            op, a, extra = operations(left, inside)
            for dwell in (1, 12):
                for other in ("native", "echo", "action"):
                    result = trial(op, a, dwell, other)
                    rows.append(
                        dict(
                            contact=[x, y],
                            inner=inner,
                            outer=outer,
                            F=int(op[0, 0, 0]),
                            inside=inside,
                            balance=[list(zip(pool[: len(v)], v)) for v in extra],
                            dwell=dwell,
                            changed=other,
                            **result,
                        )
                    )
    assert len(rows) == 36
    return dict(
        manifest=HASH,
        sphere=digest(ARCHIVE),
        design=digest(HERE / "DESIGN.md"),
        unit=UNIT,
        rows=rows,
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    ap = argparse.ArgumentParser()
    ap.add_argument("--archive-only", action="store_true")
    opt = ap.parse_args()
    print(json.dumps(run(not opt.archive_only), separators=(",", ":")))
