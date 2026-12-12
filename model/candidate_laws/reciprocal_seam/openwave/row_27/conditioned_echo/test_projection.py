"""Can the independent three-port experiment predict the whole return?"""

import json
from sympy import Matrix, Rational, eye, diag

from model.candidate_laws.reciprocal_seam.openwave.row_27.conditioned_echo import routes
from model.candidate_laws.reciprocal_seam.openwave.row_26.free_attraction.cuts.common import (
    Wiring,
)


def test_external_projection_predicts_recorded_fronts():
    other = routes.HERE.parents[1] / "experiments/static_exterior"
    readings = json.loads((other / "ports.json").read_text())
    probes = json.loads((routes.HERE / "measurements.json").read_text())
    assert probes["journal_sha256"] == readings["sphere_sha256"]
    core = [21, 27, 25]
    w = Wiring()
    C = Matrix(w.C)
    A = diag(*(Rational(x) for x in w.base.areas))
    L = C.T * C
    face = {
        tuple(sorted((*w.base.seams[i], sign) for i, sign in row.items())): j
        for j, row in enumerate(w.base.curl)
    }
    ids = {a: face[routes.oriented(a)] for a in routes.RINGS}
    marks = sides = 0
    for k, receipt in enumerate(readings["copies"]):
        G = eye(C.cols)
        for i, a in enumerate(core):
            for j, b in enumerate(core):
                G[a, b] = Rational(receipt["projection"][i][j])
        # Each shut spoke identifies the two incident core faces. The
        # complementary projection removes just their difference vectors.
        rows = [w.index(59, x) for x in receipt["missing"]]
        orth = eye(C.cols)
        if rows:
            R = C[rows, :]
            orth -= R.T * (R * R.T).inv() * R
        assert G == orth
        if k >= 3:
            continue
        data = probes["panels"][k]
        assert [data["closed"]] == receipt["missing"]
        K = G * A.inv() * L / 9
        for station in data["stations"].values():
            for name in ("prediction", "reply_prediction"):
                if name not in station:
                    continue
                row = station[name]
                s = ids[row["source"]]
                a = ids[row["target"]]
                y = eye(K.rows)[:, s]
                prev = y
                for t in range(1, 7):
                    E = C * y
                    y, prev = 2 * y - prev - K * y, y
                    B = 3 * (y[a] - prev[a])
                    if B:
                        break
                assert t == row["first"] and B == Rational(row["magnetic"])
                for (i, j), r in zip(
                    routes.edges(row["target"]), row["rim"], strict=True
                ):
                    z = w.index(min(i, j), max(i, j))
                    assert -C[z, a] * E[z] == Rational(r)
                    sides += 1
                marks += 1
    assert (marks, sides) == (39, 222)
