"""Can the charged source prepare a second one-quantum direction with identical line weights?"""

from pathlib import Path
import json
import networkx as nx
import numpy as np
from matched import routes
from acceptance import build_settings
from source_span import camera, need, swap_term, edge, WEAK_DOWN, WEAK_UP
from direction import METER

HERE = Path(__file__).parent


def check_routes(edges, faces, ids, info, C):
    graph = nx.Graph(edges)
    stock = dict.fromkeys(graph, WEAK_UP)
    stock.update(dict.fromkeys(info["compensators"], 1))
    stock[info["charged_station"]] = WEAK_DOWN
    stock.update(zip(faces[METER], (1, 2, 3, 4, 5, 0)))
    ix = {e: i for i, e in enumerate(edges)}
    lengths = []
    for f in ids:
        path = routes(graph, info["positive_route"][:2], faces[f])
        lengths.append(len(path))
        for sign in (1, -1):
            labels = stock.copy()
            delta = np.zeros(len(edges), int)
            for a, b in path[::sign]:
                need(graph.has_edge(a, b), "Gateway")
                t = swap_term(labels[a], labels[b])
                labels[a], labels[b] = t.left, t.right
                delta[ix[edge(a, b)]] += int(t.flux) * (1 if a < b else -1)
            need(
                labels == stock and np.array_equal(delta, sign * 3 * C[:, f]), "Winding"
            )
    return lengths


def phases(f, fixed):
    groups = [[], [], []]
    sums = np.zeros(3)
    for i in np.argsort(-abs(f)) if fixed is None else []:
        j = np.argmin(sums)
        groups[j].append(int(i))
        sums[j] += abs(f[i]) ** 2
    if fixed is not None:
        groups = fixed
        need(sorted(sum(groups, [])) == list(range(len(f))), "Partition")
        sums = np.array([sum(abs(f[i]) ** 2 for i in group) for group in groups])
    a, b, c = sums
    need(max(sums) < 0.5, "Triangle")
    q = np.exp(1j * np.arccos((c * c - a * a - b * b) / (2 * a * b)))
    p = np.ones(len(f), complex)
    p[groups[1]] = q
    p[groups[2]] = -(a + b * q) / c
    return f * p, groups, sums


def run(fixed=None):
    chart, edges, faces, j, info, C, K, _, _ = camera()
    ids = sorted(nx.node_connected_component(nx.from_numpy_array(K), j))
    lengths = check_routes(edges, faces, ids, info, C)
    K = K[np.ix_(ids, ids)]
    k, V = np.linalg.eigh(K)
    nu = np.sqrt(k - k * k / 36)
    U = V * ((nu - 1j * k / 6) / np.sqrt(36 * nu))
    step = np.exp(-2j * np.arcsin(np.sqrt(k) / 6))
    Z = 3 * U
    f = Z[ids.index(j)] / np.linalg.norm(Z[ids.index(j)])
    g, groups, sums = phases(f, fixed)
    c = np.linalg.solve(Z.T, g)
    need(
        abs(np.vdot(f, g)) < 1e-12
        and np.max(abs(abs(f) - abs(g))) < 1e-12
        and np.linalg.norm(Z.T @ c - g) < 1e-12,
        "Partner",
    )
    G = Z.conj() @ Z.T
    L = abs(c) @ np.exp(G.diagonal().real / 2)
    norm = np.vdot(c, np.sinh(G) @ c).real
    need(norm >= 1, "Odd weights")
    # Equal diagonal returns, potentially unequal transfer after mixing.
    pair = np.column_stack([f, g])
    response = [pair.conj().T @ (step[:, None] ** t * pair) for t in range(33)]
    need(max(abs(R[0, 0] - R[1, 1]) for R in response) < 1e-12, "Same lines")
    gaps = [np.ptp(np.linalg.svd(R, compute_uv=False)) for R in response]
    where = int(np.argmax(gaps))
    need(gaps[where] > 0.01, "Mixing")
    old = json.loads((HERE / "matched.json").read_text())
    labels = old["faces"]
    active = [ids.index(x) for x in labels]
    y = Z[ids.index(j)]
    Y, M, settings, _ = build_settings(U[active], y * step**49, y * step**13, labels, K)
    # Evaluate all odd number sectors of the new source, including the non-single tail.
    W = Y * step**13
    h = W @ Z.T
    amp = M @ ((4 / 3 * np.sinh(h) - np.sinh(2 * h) / 6) @ c) / np.sqrt(norm)
    rates = abs(amp) ** 2
    n = 2**24
    counts = np.random.default_rng(1557806151).binomial(n, rates)
    need(
        np.array_equal(
            np.array(settings),
            json.loads((HERE / "acceptance.json").read_text())["settings"],
        ),
        "Same detector",
    )
    return dict(
        release=(
            chart["release"] if "release" in chart else old["calibration"]["release"]
        ),
        manifest=chart["manifest_sha256"],
        faces=ids,
        lengths=lengths,
        groups=groups,
        group_weights=sums.tolist(),
        weights=[[x.real, x.imag] for x in c],
        success=norm / L**2,
        conditional_single=1 / norm,
        largest_split=where,
        gain_gap=float(gaps[where]),
        gains=np.linalg.svd(response[where], compute_uv=False).tolist(),
        seed=1557806151,
        trials=n,
        counts=counts.tolist(),
        sum_rates=float(rates.sum()),
        total=int(counts.sum()),
    )


if __name__ == "__main__":
    import sys

    p = HERE / "same_lines.json"
    r = run(None if "--write" in sys.argv else json.loads(p.read_text())["groups"])
    if "--write" in sys.argv:
        p.write_text(json.dumps(r, indent=2) + "\n")
    else:
        old = json.loads(p.read_text())
        for key in (
            "weights",
            "group_weights",
            "success",
            "conditional_single",
            "gain_gap",
            "gains",
            "sum_rates",
        ):
            need(np.allclose(old.pop(key), r.pop(key), rtol=0, atol=1e-11), key)
        need(old == r, "Receipt")
