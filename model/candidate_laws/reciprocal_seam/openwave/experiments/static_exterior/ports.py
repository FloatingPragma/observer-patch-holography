"""Exterior loop pulses around a strict birth, in the registered c2 and c3 conventions."""

import argparse
from fractions import Fraction as F
import json
from pathlib import Path

import numpy as np
from sympy import Matrix, Rational, diag, eye, ones, zeros

from ...row_26.free_attraction.cuts.common import LEAVES, Wiring, X, inputs
from ...row_26.operational_coarea.consensus_code.instrument import (
    neighbourhood,
    release,
    require,
)
from ...row_26.operational_coarea.consensus_code.optics import collider, edge
from ...row_26.operational_coarea.consensus_code.stock_transfer import transfer

HERE = Path(__file__).resolve().parent
CORE = [21, 27, 25]  # opposite the 57, 58 and 56 ports
PILOTS = [22, 19, 24]
HOLD = Matrix([2, -3, 1])
AXES = (ones(3, 1), Matrix([2, -1, -1]), Matrix([0, 1, -1]))
MIXED = Matrix([2, -3, 4])
STEPS = 10


def floats(y):
    return np.asarray(y, dtype=float)


def plain(y):
    return [[str(t) for t in row] for row in y.tolist()]


def prepare(w, base, build, closed):
    switches = base["enrolled"].copy()
    for k, y in enumerate(LEAVES):
        switches[X, k] = switches[y, base["back"][X, k]] = k not in closed
    chart = build(base | {"enrolled": switches}, observer=X)
    rows = [w.index(*edge(chart, i)) for i in range(chart.S)]
    require(chart.F == 28 - len(closed), "Unexpected number of sectors")
    return chart, rows


def bank(w, base, build, stepper, closed):
    """Three pilots, two held combinations and all blank-subtracted seam marks."""
    c, rows = prepare(w, base, build, closed)
    C = Matrix(w.C[rows])
    L = Matrix(w.L)
    outside = [j for j in range(L.rows) if j not in CORE]
    require(L.extract(CORE, CORE) == 7 * eye(3) - ones(3), "Irregular star")
    require(L.extract(CORE, PILOTS) == -eye(3), "Need three private loops")
    A = [Rational(round(6 * x), 6) for x in w.A]
    require(all(A[j] == 1 for j in CORE + PILOTS), "Pilot area")
    Ainv = diag(*(1 / a for a in A))
    require(not np.any(w.C.sum(1)), "Inconsistent orientations")
    ports = [
        next(i for i in range(c.S) if C[i, j] * C[i, k] == -1)
        for j, k in zip(PILOTS, CORE, strict=True)
    ]
    # Oriented potential differences and circulations only. The unknown
    # additive gauge is fixed by the launched loops and zero initial b.
    full = prepare(w, base, build, ())[0]
    outside_map = [int(c.face[np.where(full.face == j)[0][0]]) for j in outside]
    require(len(set(outside_map)) == len(outside), "Merged exterior pilots")
    for j, k in zip(outside, outside_map, strict=True):
        col = c.C[:, k].toarray().ravel()
        require(
            any(np.array_equal(col, s * w.C[rows, j]) for s in (1, -1))
            and 6 * A[j] == int(c.area6[k]),
            "Exterior chart changed",
        )
    reader = stepper(c)
    probe = eye(L.rows)[:, PILOTS]
    y0 = probe * Matrix.hstack(eye(3), HOLD, MIXED)
    # A reproducible, nonzero common circulation is subtracted in hardware.
    background = floats(C * probe[:, 0])
    E = np.column_stack((background, background + floats(C * y0)))
    b = np.zeros((c.F, E.shape[1]))
    raw = []
    for _ in range(STEPS):
        reader.step(E, b)
        raw.append(E[:, 1:] - E[:, 0:1])

    # From exterior circulations and the common launch, reconstruct the
    # exterior potential advances. A private seam gives each inner value.
    def sample(n):
        return np.column_stack(
            [raw[n][i] * int(C[i, PILOTS[k]]) for k, i in enumerate(ports)]
        ).T

    # Exact pilot units from the first two readings. First infer P,
    # then infer the internal restoring force on its image.
    y1 = y0 - Ainv * L * y0 / 9
    for j in CORE:
        y1[j, :] = zeros(1, y0.cols)
    inside = floats(y1[PILOTS, :3]) - sample(0)[:, :3]
    P = Matrix(np.rint(54 * inside).astype(int)) / 6
    require(
        P.T == P and P * P == P and P * ones(3, 1) == ones(3, 1),
        "First marks do not give a projection",
    )
    for i, j in enumerate(CORE):
        y1[j, :] = (P * y0[PILOTS, :] / 9)[i, :]
    np.testing.assert_allclose(floats(C * y1), raw[0], atol=2e-13, rtol=0)
    y2 = 2 * y1 - y0 - Ainv * L * y1 / 9
    inner2 = floats(y2[PILOTS, :3]) - sample(1)[:, :3]
    # 81*u2 = 18 P + 9 P W y1 - K P, W is exterior incidence.
    W = -L.extract(CORE, outside)
    drive = 18 * P + 9 * P * W * y1[outside, :3]
    KP = Matrix(np.rint(6 * (floats(drive) - 81 * inner2)).astype(int)) / 6
    second = y2[PILOTS, :3] - (drive - KP) / 81
    require(KP == (7 * eye(3) - ones(3)) * P, "Wrong return poles")
    # Predict on unmerged coordinates. No later measured sample is an input.
    prev = cur = y0
    for marks in raw:
        nxt = 2 * cur - prev - Ainv * L * cur / 9
        u = (
            2 * cur[CORE, :]
            - prev[CORE, :]
            + (P * W * cur[outside, :] - KP * cur[CORE, :]) / 9
        )
        for i, j in enumerate(CORE):
            nxt[j, :] = u[i, :]
        np.testing.assert_allclose(floats(C * nxt), marks, atol=3e-13, rtol=0)
        prev, cur = cur, nxt
    return P, dict(
        missing=[LEAVES[j] for j in closed],
        ports=[list(edge(c, i)) for i in ports],
        first=plain(Matrix(np.rint(54 * sample(0)[:, :3]).astype(int)) / 54),
        second=plain(second),
        projection=plain(P),
        restoring=plain(KP),
        rank=P.rank(),
        held_last=plain((C * cur)[ports, 3:]),
        seams=c.S,
        held_readings=c.S * (STEPS * 5 - 6),
    )


def experiment():
    info = inputs()
    require(
        info["manifest_sha256"]
        == "dd98ef3fee08a642666aa16e93f2113458f986dc3bd88e3c99f010314e80107a",
        "Different release",
    )
    base, _ = release(1, X)
    w = Wiring()
    build, stepper, digests = collider()
    receipts, projections = [], []
    for cuts in ((0,), (1,), (2,), (), (0, 1)):
        p, receipt = bank(w, base, build, stepper, cuts)
        projections.append(p)
        receipts.append(receipt)
    require(projections[3] == eye(3) and projections[4] == ones(3) / 3, "Control")

    def average(weights):
        return sum(
            (p * n for p, n in zip(projections[:3], weights, strict=True)), zeros(3)
        ) / sum(weights)

    data = transfer(
        X,
        LEAVES,
        neighbourhood(base, X, LEAVES),
        [{"area_in_pilot_units": a} for a in (1, 2, 2)],
    )
    for row in data["runs"]:
        x = Rational(row["conditional_fraction"])
        mean = average(row["accepted"])
        gains = (1, (1 + 3 * x) / 4, 3 * (1 - x) / 4)
        for a, g in zip(AXES, gains, strict=True):
            require(mean * a == g * a, "Symmetry prediction")
        row["gains"] = list(map(str, gains))
        row["all_attempts"] = plain(average([data["trials_per_mask"]] * 3))
    lo, _, hi = data["runs"]
    dx = F(hi["conditional_fraction"]) - F(lo["conditional_fraction"])
    require(
        F(hi["regional_energy"]) - F(lo["regional_energy"]) == dx * F(965, 84),
        "Energy meter",
    )
    return json.loads(
        json.dumps(
            dict(
                **info,
                **digests,
                launch_faces=PILOTS,
                axes=[plain(v.T)[0] for v in AXES],
                copies=receipts,
                comparison=data,
                steps=STEPS,
                contrast=str(dx),
                gain_change=str(dx * F(3, 4)),
                held=sum(t["held_readings"] for t in receipts),
            ),
            default=int,
        )
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--verify", action="store_true")
    path = HERE / "ports.json"
    result = experiment()
    if parser.parse_args().verify:
        require(json.loads(path.read_text()) == result, "Receipt changed")
    else:
        path.write_text(json.dumps(result, indent=2) + "\n")
    print(result["held"], result["contrast"], result["gain_change"])
