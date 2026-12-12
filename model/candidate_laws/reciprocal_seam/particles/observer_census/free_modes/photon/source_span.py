"""Three local sends and rational instantaneous launch rigidity on the scored opening."""

import json
from pathlib import Path
import networkx as nx
import numpy as np
import sympy as sp
from delay_pair import camera, field, launch, need
from direction import swap_term, edge, sides, CHARGE_THIRDS
from model.experiments.joined_seam.replay import WEAK_DOWN, WEAK_UP

TIMES = (0, 9, 15, 32)
FACES = (67, 68, 143)


def circuit(graph, home, rim):
    path = min(
        (nx.shortest_path(graph, home, v) for v in rim), key=lambda p: (len(p), p)
    )
    i = rim.index(path[-1])
    return path + list(rim[i + 1 :]) + list(rim[: i + 1]) + path[-2::-1]


def prepare(edges, faces, info, C, initial):
    home = info["charged_station"]
    g = nx.Graph(edges)
    g.remove_nodes_from(info["compensators"])
    stock = dict.fromkeys(nx.Graph(edges), WEAK_UP)
    stock[home] = WEAK_DOWN
    stock.update(dict.fromkeys(info["compensators"], 1))
    index = {e: i for i, e in enumerate(edges)}
    divergence = dict.fromkeys(stock, 0)
    for (a, b), v in zip(edges, initial):
        divergence[a] += int(v)
        divergence[b] -= int(v)
    need(
        all(divergence[a] == CHARGE_THIRDS[b] for a, b in stock.items()),
        "Parked references",
    )
    paths = {}
    tests = dict(park=0 * initial)
    for f in FACES:
        paths[f] = circuit(g, home, faces[f])
        for sign in (1, -1):
            labels = stock.copy()
            flux = initial.copy()
            route = paths[f][::sign]
            for a, b in zip(route, route[1:]):
                i = index[edge(a, b)]
                ori = 1 if a < b else -1
                t = swap_term(labels[a], labels[b], int(flux[i]) * ori)
                labels[a], labels[b] = t.left, t.right
                flux[i] = ori * t.flux
            need(
                labels == stock and np.array_equal(flux - initial, 3 * sign * C[:, f]),
                "Booked current",
            )
            if sign == 1:
                tests[str(f)] = flux - initial
    return paths, tests


def local(edges, faces, C, K, initial, tests):
    contacts = np.flatnonzero(np.any(C, axis=1))
    digest, bank = launch(
        field.COLLIDER,
        [edges[i] for i in contacts],
        faces,
        initial[contacts],
        {k: v[contacts] for k, v in tests.items()},
        max(TIMES),
    )
    basis = C[contacts][:, FACES]
    rims = np.stack([basis.T @ (bank[str(f)] - bank["park"]).T for f in FACES], axis=1)
    measured = [sp.Matrix(rims[:, :, 0].tolist()) / 3]
    for t in TIMES[1:]:
        measured.append(
            sp.Matrix((rims[:, :, t] + 9 * rims[:, :, t - 1]).tolist()) / (6 * 9**t)
        )
    step = 18 * np.eye(len(K), dtype=object) - K
    X = np.eye(len(K), dtype=object)[:, FACES]
    Y = step @ X
    need(measured[0] == sp.Matrix(K[np.ix_(FACES, FACES)]), "Rim calibration")
    for n in range(1, max(TIMES) + 1):
        if n in TIMES:
            predicted = sp.Matrix((K[list(FACES)] @ Y).tolist()) / (2 * 9**n)
            need(predicted == measured[TIMES.index(n)], "Free recurrence")
        X, Y = Y, step @ Y - (162 if n == 1 else 81) * X
    null = sp.Matrix.hstack(*(a[:, 0] for a in measured)).nullspace()
    need(len(null) == 1, "Unique weights")
    d = null[0] / sum(abs(x) for x in null[0][1:])
    H = sum((x * A for x, A in zip(d, measured)), sp.zeros(3))
    if H.trace() < 0:
        H, d = -H, -d
    B = H[1:, 1:] - sp.eye(2) * sp.Rational(206, 1000)
    need(
        H == H.T and H[:, 0] == sp.zeros(3, 1) and B[0, 0] > 0 and B.det() > 0,
        "Separation",
    )

    def score(x):
        return float((x.T * H * x)[0] / (x.T * measured[0] * x)[0])

    return dict(
        engine=digest,
        delays=TIMES,
        returns=[[[str(x) for x in row] for row in a.tolist()] for a in measured],
        weights=list(map(str, d)),
        block=[[str(x) for x in row] for row in H[1:, 1:].tolist()],
        individual=[score(sp.eye(3)[:, i]) for i in range(3)],
        difference=score(sp.Matrix([0, 1, -1])),
    )


def global_check(K, j):
    poly = sp.Matrix(K).charpoly().as_poly()
    x = poly.gen
    p = poly.exquo(sp.Poly((x - 6) * (x - 7) * (x - 8), x))
    need(p.degree() == 100 and p.eval(6) * p.eval(7) * p.eval(8) != 0, "Band")
    # Exact annihilation, with no numerical frequency thresholds.
    e = np.eye(len(K), dtype=object)[:, j]
    v = e.copy()
    for a in p.all_coeffs()[1:]:
        v = K @ v + int(a) * e
    need(not np.any(v), "Support")
    reductions = {}
    possible = set(range(1, 100))
    for prime in [5, 19]:
        f = p.set_modulus(prime)
        factors = f.factor_list()[1]
        need(all(m == 1 for _, m in factors), "Squarefree reduction")
        deg = sorted(g.degree() for g, _ in factors)
        reductions[prime] = deg
        subset = {0}
        for n in deg:
            subset |= {a + n for a in subset}
        possible &= subset
    need(not possible and reductions[5] == [1, 1, 98], "Irreducible and no square root")
    return dict(
        degree=p.degree(),
        reductions=reductions,
        coefficients=list(map(int, p.all_coeffs())),
    )


def run():
    chart, edges, faces, source, info, C, K, initial, J = camera()
    ids = sorted(nx.node_connected_component(nx.from_numpy_array(K), source))
    need(
        len(ids) == 103
        and [i for i in ids if info["charged_station"] in faces[i]] == [source]
        and sorted(np.flatnonzero(K[source]).tolist()) == list(FACES),
        "Source neighbourhood",
    )
    paths, tests = prepare(edges, faces, info, C, initial)
    result = global_check(K[np.ix_(ids, ids)], ids.index(source))
    return dict(
        release=field.RELEASE,
        manifest=chart["manifest_sha256"],
        paths=paths,
        local=local(edges, faces, C, K, initial, tests),
        component=result,
    )


if __name__ == "__main__":
    import sys

    f = Path(__file__).with_suffix(".json")
    r = json.dumps(run(), indent=2) + "\n"
    if "--write" in sys.argv:
        f.write_text(r)
    else:
        need(f.read_text() == r, "Receipt")
