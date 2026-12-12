"""Predict withheld electric comparisons from a minimal set on the scored camera."""

from pathlib import Path
import networkx as nx
import numpy as np
from direction import (
    load_chart,
    field,
    hashlib,
    json,
    need,
    SOURCE,
    prepare_arms,
    signed_incidence,
    METER,
    sides,
    edge,
    CHARGE_THIRDS,
    winding,
    launch,
)
from routes import T


def check():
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
    contacts = [e for e in edges if any(i in ids for i, _ in inc.get(e, []))]
    C = np.zeros((len(contacts), len(ids)), dtype=int)
    for j, e in enumerate(contacts):
        for i, s in inc[e]:
            C[j, ids.index(i)] = s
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

    # Multi-source BFS, starting at each single-face boundary.
    row = {}
    for j, e in enumerate(contacts):
        if len(inc[e]) == 1:
            row.setdefault(inc[e][0][0], j)
    paths = nx.multi_source_dijkstra_path(graph, sorted(row), weight=None)
    order = sorted(ids, key=lambda i: (len(paths[i]), i))
    L = np.zeros((len(ids), len(contacts)), dtype=int)
    for i in order:
        k = ids.index(i)
        if len(paths[i]) > 1:
            p = paths[i][-2]
            row[i] = contacts.index(graph[i][p]["seam"])
            L[k] = -C[row[i], ids.index(p)] * L[ids.index(p)]
        L[k, row[i]] = 1
        L[k] *= C[row[i], k]
    need(np.array_equal(L @ C, np.eye(len(ids), dtype=int)), "left inverse")
    selected = [row[i] for i in ids]
    held = sorted(set(range(len(contacts))) - set(selected))
    predict = C[held] @ L[:, selected]
    need(np.array_equal(predict @ C[selected], C[held]), "universal")
    need(len(held) == 340 and len(set(selected)) == 103, "detector count")
    require_terms = int(np.abs(predict).sum(axis=1).max())
    need(require_terms == 4, "error budget")
    counts = {}
    for label in ("A", "B"):
        observed = replay[label] - replay["blank"]
        y = observed[:, selected] @ predict.T
        need(np.array_equal(y, observed[:, held]), "held comparisons")
        changed = observed[:, held].copy()
        changed[-1, 0] += 1
        need(np.count_nonzero(changed - y) == 1, "single altered record")
        counts[label] = int(np.count_nonzero(y))
    return dict(
        manifest=chart["manifest_sha256"],
        engine=digest,
        through=T,
        contacts=len(contacts),
        held=len(held),
        nonzero=counts,
        max_terms=int(np.abs(predict).sum(axis=1).max()),
        inputs={i: contacts[row[i]] for i in ids},
    )


if __name__ == "__main__":
    import sys

    path = Path(__file__).with_suffix(".json")
    s = json.dumps(check(), indent=2, default=int) + "\n"
    if "--write" in sys.argv:
        path.write_text(s)
    else:
        need(path.read_text() == s, "receipt")
