"""Independent resolvent test of the six-owner cone response on closed meshes."""

import argparse
import json
from hashlib import sha256
from math import exp, pi, sqrt
from pathlib import Path

import networkx as nx
import numpy as np
from scipy import sparse
from scipy.sparse.linalg import splu

from ....receipts import matches
from ..cone.lattice import DIRECTIONS, compare
from ..cone.measure import limits

HERE = Path(__file__).resolve().parent
DEPTHS = (1, 2, 3, 4)


def mesh(k):
    """Glue triangular grids by barycentric weights on each common edge."""
    graph = nx.icosahedral_graph()
    triangles = [
        tuple(sorted(t)) for t in nx.enumerate_all_cliques(graph) if len(t) == 3
    ]
    assert len(triangles) == 20
    nodes = {}
    edges = set()
    local = None
    for face in triangles:
        grid = {}
        for a in range(k + 1):
            for b in range(k + 1 - a):
                sig = tuple(
                    (z, j) for z, j in zip(face, (k - a - b, a, b), strict=True) if j
                )
                grid[a, b] = nodes.setdefault(sig, len(nodes))
                for diw, djw in ((-1, 0), (0, -1), (-1, 1)):
                    v = grid.get((a + diw, b + djw))
                    if v is not None:
                        edges.add(tuple(sorted((v, grid[a, b]))))
        if local is None:
            local = grid
    assert len(nodes) == 10 * k**2 + 2 and len(edges) == 30 * k**2
    i, j = np.array(sorted(edges)).T
    e = sparse.csc_matrix((np.ones(len(i)), (i, j)), shape=(len(nodes), len(nodes)))
    a = e + e.T
    deg = np.asarray(a.sum(axis=0)).ravel()
    assert set(deg) == {5, 6} and (deg == 5).sum() == 12
    return sparse.diags(deg, format="csc") - a, deg / 6, local


def source(local, size, depths):
    # Six unit bond differences per station. Add them for two-hop costs.
    out = np.zeros((size, len(depths) * 6))
    for r, i in enumerate(depths):
        for col, direction in enumerate(DIRECTIONS):
            out[local[i, i], r * 6 + col] = 1
            out[local[tuple(i + direction)], r * 6 + col] = -1
    return out


def costs(k, depths=DEPTHS, h=0.34):
    L, A, local = mesh(k)
    P = source(local, len(A), depths)
    mass = sparse.diags(A, format="csc")
    H = mass - L / 36
    total = np.zeros((2, len(depths), 6))

    def add(Y, weight):
        Y -= ((A @ Y) / A.sum())[None, :]
        w = Y.reshape(len(A), len(depths), 6)
        for j, field in enumerate((w, w + np.roll(w, -1, axis=2))):
            total[j] += weight * np.einsum("i,ijk,ijk->jk", A, field, field)

    # Complete the lower tail by the s=0 limit. Removing one row and
    # column fixes the additive constant before area centering.
    low = round(-11 / h)
    high = round(11 / h)
    options = dict(permc_spec="MMD_AT_PLUS_A", diag_pivot_thresh=0.0)
    pinned = splu(L[1:, 1:].tocsc(), **options)
    Y = np.vstack((np.zeros(P.shape[1]), pinned.solve(P[1:])))
    add(Y, exp(h * low) / (exp(h) - 1))
    for j in range(low, high + 1):
        s = exp(j * h)
        add(splu((L + s**2 * H).tocsc(), **options).solve(P), s)
    return total * (4 * h / pi)


def run_one(k):
    a = costs(k)
    b = costs(k, h=0.285)
    diff = np.max(abs(a - b))
    assert diff < 1e-9
    result = []
    for j, n in enumerate(DEPTHS):
        point = np.array([0, sqrt(3) * n])
        x = compare(*b[:, j, :], point)
        assert abs(x["-3"]["transverse"]) < 1e-11
        result.append(
            dict(
                depth=2 * n,
                costs=[[round(z, 11) for z in row] for row in b[:, j, :]],
                scaled={c: round(v["scaled_inward"] * 1e6, 5) for c, v in x.items()},
            )
        )
    return dict(pitches=k, stations=result)


def summarize(rows):
    prior = json.loads((HERE.parent / "cone/measurements.json").read_bytes())[
        "spheres"
    ][1]
    manifest = (HERE.parents[3] / "runs/manifest.json").read_bytes()
    assert sha256(manifest).hexdigest() == prior["manifest_sha256"]
    assert prior["level"] == 4 and [r["pitches"] for r in rows] == [16, 32, 64]
    shots = [r for r in prior["readings"] if r["center"][0] == 0]
    assert len(shots) == len(rows[0]["stations"])
    for station in rows[0]["stations"]:
        (shot,) = [r for r in shots if r["depth"] == station["depth"]]
        np.testing.assert_allclose(
            station["costs"], [shot["costs_one"], shot["costs_two"]], atol=7e-10, rtol=0
        )
    # Round only after the cross-check. The angular integral sees no mesh readings.
    for row in rows:
        for r in row["stations"]:
            r["costs"] = np.round(r["costs"], 8).tolist()
            r["scaled"] = {k: round(float(v), 4) for k, v in r["scaled"].items()}
    return dict(
        release=prior["release"],
        seed=prior["seed"],
        manifest_sha256=prior["manifest_sha256"],
        archive_sha256=prior["archive_sha256"],
        faces_by_range=[t["face"] for t in sorted(shots, key=lambda t: t["depth"])],
        flat_cone_prediction={
            k: round(v["inward"] * 1e6, 4) for k, v in limits()["coefficient"].items()
        },
        meshes=rows,
    )


def experiment():
    return summarize([run_one(k) for k in (16, 32, 64)])


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--verify", action="store_true")
    args = p.parse_args()
    if not __debug__:
        raise RuntimeError("Replays require assertions.")
    data = experiment()
    if args.verify:
        assert matches(HERE / "mesh.json", data)
        print("Three closed meshes verified.")
    else:
        print(json.dumps(data, indent=2))
