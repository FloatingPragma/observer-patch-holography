"""All frequency supports of integer electric openings on the fixed field aperture."""

import argparse
import json
from pathlib import Path
import numpy as np
import sympy as sy
from modes import HERE, PREFIX, X, field, measure, launch
from preparations import digest, need, draws

GROUPS = ((14,), (59, 86), (71,))


def audit(root, ldc):
    run, m, _ = field.load(root)
    edges, faces, opening, c = field.incidence(m)
    old, new, z, _ = field.listeners(m, edges, c)
    selected = [j for group in GROUPS for j in group]
    names = {a for j in selected for a in edges[j]}
    need(len(names) == 8, "Overlapping pairs")

    def table(file, dtype, shape):
        rel = run["run"] + "/material/" + file
        path = root / rel
        need(digest(path) == run["files"][rel]["sha256"], "Identity " + file)
        return np.memmap(path, mode="r", dtype=dtype, shape=shape)

    n = run["owners"]
    keys = table("keys.u64", "<u8", n)
    graph = table("neighbors.u32", "<u4", (n, 3))
    targets = []
    for i in selected:
        a, b = edges[i]
        for u, v in ((a, b), (b, a)):
            k = int(keys.searchsorted(u))
            need(
                int(keys[k]) == u and set(map(int, keys[graph[k]])) & names == {v},
                "Crosscontact",
            )
        low = 0 if i in (59, 71) else 2
        src = dict(
            edge=i, owners=[a, b], loads=[low, 2 - low], before=0 if low == 0 else -3
        )
        src["flux"] = next(draws(m["seed"], 1, [src]))
        need(abs(src["flux"]) == 3, "Quiet draw")
        targets.append(src)
    deltas = {}
    for mask in range(8):
        trial = -opening
        for src in targets:
            if any(
                mask & (1 << k) and src["edge"] in group
                for k, group in enumerate(GROUPS)
            ):
                trial[src["edge"]] += src["flux"]
        deltas[str(mask)] = trial
    kernel, read = launch(ldc, edges, faces, opening, deltas, PREFIX)
    G = c.T @ c
    chi = sy.Poly(sy.Matrix(G.tolist()).charpoly(X).as_expr(), X)
    f6, f7 = sy.Poly(X - 6, X), sy.Poly(X - 7, X)
    p = chi.exquo(f6 * f7)
    need(p.degree() == 25 and p.is_irreducible, "Unexpected support")
    out = []
    for mask, trial in enumerate(deltas.values()):
        factors = [f for k, f in enumerate((f6, f7, p)) if mask & (1 << k)]
        expected = sy.Poly(1, X)
        for f in factors:
            expected *= f
        record = field.increments(read[str(mask)])
        observed = sy.Poly(1, X)
        degrees = []
        for i in old + new:
            y = record[:, i]
            local = measure(y) if any(y) else sy.Poly(1, X)
            degrees.append(local.degree())
            observed = sy.lcm(observed, local)
        need(expected == observed, "Wrong support")
        q = -c.T @ (opening + trial)
        if mask == 1:
            need(np.array_equal(q, 3 * z[0]), "First mode")
        if mask == 2:
            need(np.array_equal(q, 3 * z[1]), "Second mode")
        prev = 0 * q
        for step in record:
            need(np.array_equal(step, c @ q), "Unexpected step")
            prev, q = q, 18 * q - G @ q - 81 * prev
        out.append(
            dict(
                factors=[
                    label for k, label in enumerate(("6", "7", "p")) if mask & (1 << k)
                ],
                edges=list(map(int, np.flatnonzero(trial + opening))),
                listener_degrees=degrees,
                frequencies=observed.degree(),
            )
        )
    return dict(
        run=run["run"],
        release=run["release"],
        manifest_sha256=field.MANIFEST,
        collider_sha256=kernel,
        seed=m["seed"],
        shot=1,
        samples=PREFIX,
        listeners=["near", "far", "isolated", "connected"],
        targets=targets,
        supports=out,
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--archive", type=Path, default=field.MOUNT)
    parser.add_argument("--collider", type=Path, default=field.COLLIDER)
    parser.add_argument("--verify", action="store_true")
    opt = parser.parse_args()
    result = audit(opt.archive, opt.collider)
    data = json.dumps(result, indent=2, allow_nan=False) + "\n"
    out = HERE / "supports.json"
    if opt.verify:
        need(out.read_text() == data, "Receipt mismatch")
    else:
        out.write_text(data)
    print([r["frequencies"] for r in result["supports"]])
