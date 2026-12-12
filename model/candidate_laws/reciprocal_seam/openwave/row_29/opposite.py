"""Compare reciprocal readings of a three-loop send across one complete sphere."""

from hashlib import sha256
import json
from pathlib import Path
import networkx as nx
import numpy as np

from .forced_step.forced_step import archive, SEED, ROOT, RUNS, require
from .finite_pulse import ElectricField, CHARGE_THIRDS, WEAK_DOWN, WEAK_UP, swap_term
from ..row_26.operational_coarea.consensus_code.optics import collider


def send(ch, graph, faces, C):
    edges = list(zip(ch.seam_a.tolist(), ch.seam_b.tolist()))
    off = set(graph)
    routes = []
    for f in faces:
        successor = {}
        for (a, b), sign in zip(edges, C[:, f]):
            if sign:
                if sign < 0:
                    a, b = b, a
                successor[a] = b
                off.discard(a)
        path = [3]
        for _ in successor:
            path.append(successor[path[-1]])
        require(path[-1] == 3 and len(set(path)) == len(successor) == 6, "simple rim")
        routes.append(path)
    refs = sorted(off)[:3]
    flux = dict.fromkeys(edges, 0)
    for r in refs:
        path = nx.shortest_path(graph, 3, r)
        for a, b in zip(path, path[1:]):
            flux[min(a, b), max(a, b)] += 1 if a > b else -1
    stock = dict.fromkeys(graph, WEAK_UP)
    stock[3] = WEAK_DOWN
    stock.update(dict.fromkeys(refs, 1))
    results = []
    for path in routes + [routes[0][::-1], [3]]:
        field = ElectricField(edges, flux.copy())
        labels = stock.copy()
        charge = {a: CHARGE_THIRDS[s] for a, s in labels.items()}
        require(field.divergence() == charge, "reference")
        for a, b in zip(path, path[1:]):
            term = swap_term(labels[a], labels[b], field.read(a, b))
            field.apply_term(a, b, term)
            labels[a], labels[b] = term.left, term.right
        require(labels == stock and field.divergence() == charge, "park")
        results.append([field.read(a, b) - flux[a, b] for a, b in edges])
    delta = np.array(results).T
    require(
        np.array_equal(delta[:, 3], -delta[:, 0]) and not delta[:, 4].any(), "controls"
    )
    require(np.array_equal(delta[:, :3], 3 * C[:, faces]), "current")
    return routes, refs, delta[:, :3].astype(float) / 3


def measure():
    manifest = ROOT / RUNS / "manifest.json"
    digest = sha256(manifest.read_bytes()).hexdigest()
    require(
        digest == "dd98ef3fee08a642666aa16e93f2113458f986dc3bd88e3c99f010314e80107a",
        "release",
    )
    run = next(
        r
        for r in json.loads(manifest.read_text())["runs"]
        if r["level"] == 1 and r["seed"] == SEED
    )
    g, b, m = archive(1)
    build, Stepper, hashes = collider()
    w = dict(level=1, seed=str(SEED), owners=len(g), peers=g, back=b, enrolled=m)
    recorded = build(w, observer=3)
    ch = build(w, full=True, observer=3)
    graph = nx.from_edgelist(zip(ch.seam_a.tolist(), ch.seam_b.tolist()))
    d = nx.single_source_shortest_path_length(graph, 3)
    require([a for a in d if d[a] == max(d.values())] == [55], "opposite")
    faces = ch.face[9:12]
    C = ch.C.toarray().astype(int)
    routes, refs, E = send(ch, graph, faces, C)
    st = Stepper(ch)
    B = np.zeros((ch.F, 3))
    require(st.h == 1 / 3 and set(ch.area6) == {5, 6}, "schedule")
    # Scalar face values in units of 45^(-t). At release f(-1)=f(0).
    f = np.eye(ch.F, dtype=object)[:, faces]
    prev = None
    K = (30 // ch.area6.astype(int))[:, None] * (C.T @ C)
    basis = np.array([[1, 1], [-1, 1], [0, -2]], dtype=object)
    pattern = np.array([[0, 1, -1], [1, -1, 0], [-1, 0, 1]], dtype=object)
    first = {}
    split = {}
    gain = []
    error = 0.0
    for t in range(2 * ch.F):
        scalar = C @ f
        error = max(error, float(np.max(np.abs(E - (scalar / 45**t).astype(float)))))
        for a in range(len(g)):
            _, i, sign = ch.outward(a)
            y = scalar[i] * sign.astype(int)[:, None]
            if a == 55:
                require(np.array_equal(y, y[0, 1] * pattern), "fixed response")
                gain.append(int(y[0, 1]))
            if a in split:
                continue
            z = y @ basis
            if not z.any():
                continue
            first.setdefault(a, dict(t=t, numerator=y.tolist()))
            gram = z.T @ z
            if gram[0, 1] or gram[1, 1] != 3 * gram[0, 0]:
                split[a] = dict(t=t, gram=gram.tolist())
        prev, f = f, (45 * f if prev is None else 90 * f - 2025 * prev) - K @ f
        st.step(E, B)
    require(error < 1e-12 and len(first) == 80, "native comparison")
    return dict(
        release="20261203-electric-seams-v1",
        manifest_sha256=digest,
        archive_sha256=run["archive_sha256"],
        seed=SEED,
        engine=hashes,
        recorded_faces=recorded.face[9:12].tolist(),
        full_faces=faces.tolist(),
        paths=routes,
        references=refs,
        opposite_distance=max(d.values()),
        absolute_error_below=1e-12,
        unsplit=sorted(set(first) - set(split)),
        first=first,
        unequal=split,
        gain_numerators=gain,
    )


if __name__ == "__main__":
    import sys

    result = json.dumps(measure(), indent=2, default=int) + "\n"
    out = Path(__file__).with_suffix(".json")
    if "--write" in sys.argv:
        out.write_text(result)
    else:
        require(out.read_text() == result, "receipt")
