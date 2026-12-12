"""Can two circuit launches send independent linear responses along the same route?"""

import json
from fractions import Fraction as Q
from itertools import combinations

import networkx as nx
import numpy as np
from direction import (
    load_chart,
    SOURCE,
    prepare_arms,
    signed_incidence,
    edge,
    sides,
    CHARGE_THIRDS,
    winding,
    field,
    launch,
    hashlib,
    need,
    METER,
    APERTURE_SHA256,
)

T = 32
RECEIVERS = (19, 30, 86, 143)


def first(seq):
    for t, v in enumerate(seq):
        if v:
            return [t, str(Q(v, 9**t))]
    return None


def main():
    chart, edges, faces, source = load_chart()
    manifest = (field.MOUNT / chart["run"] / "manifest.json").read_bytes()
    need(
        hashlib.sha256(manifest).hexdigest() == chart["manifest_sha256"]
        and json.loads(manifest)["release"] == field.RELEASE,
        "Manifest",
    )
    (birth,) = [g for g in chart["gateways"] if tuple(g[:2]) == SOURCE]
    arms, info = prepare_arms(edges, faces, birth, source)
    inc = signed_incidence(faces)
    dual = nx.Graph()
    for e, items in inc.items():
        if len(items) == 2:
            (a, r), (b, s) = items
            need(not dual.has_edge(a, b), "Repeated border")
            dual.add_edge(a, b, weight=r * s, seam=e)
    ids = sorted(nx.node_connected_component(dual, source))
    graph = dual.subgraph(ids).copy()
    cut = graph[143][140]
    graph.remove_edge(143, 140)
    far = sorted(nx.node_connected_component(graph, 140))
    near = sorted(nx.node_connected_component(graph, 143))
    need(
        len(far) == 59
        and len(near) == 44
        and {19, 30} <= set(far)
        and {source, METER, 86} <= set(near),
        "Route",
    )
    contacts = [e for e in edges if any(i in ids for i, _ in inc.get(e, []))]
    C = np.zeros((len(contacts), len(ids)), dtype=int)
    for j, e in enumerate(contacts):
        for i, s in inc[e]:
            C[j, ids.index(i)] = s
    K = C.T @ C
    block = K[np.ix_([ids.index(i) for i in far], [ids.index(i) for i in near])]
    need(
        np.count_nonzero(block) == 1
        and block[far.index(140), near.index(143)] == cut["weight"],
        "Coupling",
    )
    word = (1, 2, 3, 4, 5, 0)
    need(
        set(faces[METER]).isdisjoint(
            info["positive_route"] + list(info["compensators"])
        ),
        "Meter",
    )
    initial = np.array([int(arms[0].read(*e)) for e in contacts])
    total = 0
    for (u, v), stock in zip(sides(faces[METER]), word, strict=True):
        total += CHARGE_THIRDS[stock]
        initial[contacts.index(edge(u, v))] += total * (1 if u < v else -1)
    A = np.array([int(arms[1].read(*e) - arms[0].read(*e)) for e in contacts])
    B = winding(word, 4) * C[:, ids.index(METER)]
    need(
        total == 0
        and np.array_equal(A, 3 * C[:, ids.index(source)])
        and np.array_equal(B, 3 * C[:, ids.index(METER)]),
        "Launch",
    )
    digest, replay = launch(
        field.COLLIDER,
        contacts,
        [faces[i] for i in ids],
        initial,
        dict(blank=0 * A, A=A, B=B),
        T,
    )
    detectors = {}
    for i in RECEIVERS:
        seam = min(edge(u, v) for u, v in sides(faces[i]) if len(inc[edge(u, v)]) == 1)
        detectors[i] = seam
    history = {}
    for label, J in [("A", A), ("B", B)]:
        delta = replay[label] - replay["blank"]
        increments = 3 * (delta[1:] - 9 * delta[:-1])

        def read(i):
            j = contacts.index(detectors[i])
            return [0] + list(map(int, increments[:, j] * int(C[j, ids.index(i)])))

        hist = {i: read(i) for i in RECEIVERS}
        history[label] = hist
        # Independent magnetic recurrence across the full chart.
        prev = np.zeros(len(ids), dtype=object)
        now = -3 * (C.T @ J).astype(object)
        for t in range(1, T + 1):
            need(np.array_equal(C @ now, increments[t - 1]), "All seam readings")
            prev, now = now, 18 * now - K @ now - 81 * prev
        # Predict the 59-face bank from measured 143 alone, including return paths.
        prev = np.zeros(len(far), dtype=object)
        now = prev.copy()
        k = K[np.ix_([ids.index(i) for i in far], [ids.index(i) for i in far])]
        for t in range(1, T + 1):
            need(all(now[far.index(i)] == hist[i][t] for i in (19, 30)), "Single input")
            nxt = 18 * now - k @ now - 81 * prev
            nxt[far.index(140)] -= cut["weight"] * hist[143][t]
            prev, now = now, nxt
    a, b = history.values()
    tests = {}
    for i, j in combinations((19, 30, 86), 2):
        instant = [a[i][t] * b[j][t] - b[i][t] * a[j][t] for t in range(T + 1)]
        conv = [
            sum(a[i][k] * b[j][t - k] - b[i][k] * a[j][t - k] for k in range(t + 1))
            for t in range(T + 1)
        ]
        ti = next(t for t, x in enumerate(instant) if x)
        # Bound independent absolute errors on each recovered magnetic contrast.
        eps = Q(1, 10**6)
        error = sum(
            eps * (abs(Q(x[i][k], 9**k)) + abs(Q(y[j][T - k], 9 ** (T - k)))) + eps**2
            for k in range(T + 1)
            for x, y in [(a, b), (b, a)]
        )
        tests[f"{i},{j}"] = dict(
            final=str(Q(conv[T], 9**T)),
            error_bound=str(error),
            first_instant=[ti, str(Q(instant[ti], 9 ** (2 * ti)))],
            first_convolution=first(conv),
        )
    need(
        tests["19,30"]["first_convolution"] is None
        and tests["30,86"]["first_convolution"] == [16, str(Q(2, 9**14))],
        "Rank controls",
    )
    control = tests["30,86"]
    need(abs(Q(control["final"])) > 2 * Q(control["error_bound"]), "Unresolved control")
    print(
        json.dumps(
            dict(
                run=chart["run"],
                release=field.RELEASE,
                manifest_sha256=chart["manifest_sha256"],
                camera_sha256=APERTURE_SHA256,
                engine_sha256=digest,
                launches=[source, METER],
                receivers=detectors,
                bridge=cut["seam"],
                far_faces=far,
                steps=T,
                tests=tests,
                first={
                    k: {i: first(q) for i, q in h.items()} for k, h in history.items()
                },
                scaled_magnetic=history,
            ),
            indent=2,
        )
    )


if __name__ == "__main__":
    main()
