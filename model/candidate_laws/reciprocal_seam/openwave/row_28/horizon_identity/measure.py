"""Test an unseen reciprocal return on the recorded Level 202 hexagons."""

from argparse import ArgumentParser
from hashlib import sha256
import json
from pathlib import Path
import sys
from types import SimpleNamespace

import numpy as np
import scipy.sparse as sparse
import sympy as sp

from ..central_capacity import measure as native

HERE = Path(__file__).resolve().parent
LDC = HERE.parents[6] / "large-defect-collider"
INPUT = HERE.parent / "central_capacity/readings.json"
OUTPUT = HERE / "readings.json"
R = sp.Rational


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


def require(ok, label):
    if not ok:
        raise ValueError(label)


def columns(survey, word):
    graph, seams, rings, rim, C, G, _ = survey
    stocks, ref = native.calibration(graph, seams, rings, rim, C, G)
    return native.write(graph, seams, rings, ref, stocks, word)


def readings(survey, ldc, prior):
    # Use the committed Stepper on the certified component with six corners
    # per hexagon. The native reference checks every signed reading exactly.
    folder = ldc / "science/sphere_light"
    sys.path.insert(0, str(folder))
    import light

    _, _, rings, rim, C, _, _ = survey
    require(all(len(r) == 6 for r in rings), "Elementary area")
    chart = SimpleNamespace(
        C=sparse.csr_matrix(np.array(C.tolist(), dtype=float)),
        area=lambda rule: np.ones(3),
    )
    step = light.Stepper(chart)
    words = [(0, 0), (0, 1), (0, -1), (1, 0)]
    arms = [columns(survey, w) for w in words]
    saved = {tuple(w["winds"]): w["first_six"] for w in prior["words"]}
    E = np.array([[float(arm.read(*e)) for arm in arms] for e in rim])
    b = np.zeros((3, len(arms)))
    record = []
    for t in range(7):
        raw = sp.Matrix([[arm.read(*e) for arm in arms] for e in rim])
        back = sp.Matrix([[arm.read(*reversed(e)) for arm in arms] for e in rim])
        if t == 0:
            E0 = raw[:, 0]
        require(raw == -back and raw[:, 0] == E0, "Park and facing")
        np.testing.assert_allclose(E, np.array(raw.tolist(), float), atol=1e-12, rtol=0)
        row = raw - E0 * sp.ones(1, len(words))
        require(row[:, 1] == -row[:, 2], "Reverse launch")
        if t:
            for i, (u, v) in enumerate(native.TAPS):
                k = rim.index(native.edge(u, v))
                for j, w in enumerate(words):
                    inc = (1 if u < v else -1) * (row[k, j] - record[-1][k, j])
                    require(
                        inc == R(saved[w][i][t - 1]), "Earlier two-reader increments"
                    )
        record.append(row)
        if t != 6:
            step.step(E, b)
            for arm in arms:
                arm.step()
    require(
        record[0][:, 1] == 3 * C[:, 2] and record[0][:, 3] == 3 * C[:, 0], "Winding"
    )
    return record


def polynomials():
    t = sp.symbols("t")
    series = [sp.S.One, 1 - t]
    for _ in range(5):
        series.append(sp.expand((2 - t) * series[-1] - series[-2]))
    M = sp.Matrix([[p.coeff(t, j) for j in range(7)] for p in series])
    v = sp.expand(((9 * t - 6) ** 3 - 2 * (9 * t - 6)) ** 2)
    return M.inv(), sp.Matrix([[v.coeff(t, j) for j in range(7)]]) * M.inv()


def decode(start, first, second, echo):
    inverse, filt = polynomials()
    moments = inverse * echo
    norm = start.dot(start)
    measured = sp.Matrix.hstack(start, start - first, second - 3 * first + 2 * start)
    H = sp.Matrix(3, 3, lambda i, j: moments[i + j])
    require(measured.T * measured == norm * H and H.det() > 0, "Visible span")
    return moments, measured, (filt * echo)[0]


def control(C, active):
    # Single additional coordinate. Its coupling is dual to the far loop.
    A = C * C.T / 9
    G = C.T * C
    z = G.inv()[:, 0]
    coupling = C * z
    require(
        9 * z.dot(z) < 1 and max(sum(abs(x) for x in G.row(i)) for i in range(3)) < 9,
        "Positive Schur complement and stable step",
    )
    K = A.row_join(coupling).col_join(coupling.T.row_join(sp.eye(1)))
    x = active.col_join(sp.zeros(1, 1))
    p = [x, x - K * x]
    for _ in range(5):
        p.append(2 * p[-1] - p[-2] - K * p[-1])
    return p, sp.Matrix([x.dot(y) / x.dot(x) for y in p])


def geometry():
    # Conditional standard for a surveyed shell of area A_screen/4.
    rows = {}
    for name, ratio in (
        ("screen_horizon", R(1, 4)),
        ("fourfold_horizon", R(1, 16)),
        ("flat", R(0)),
    ):
        value = (1 - ratio) / (2 - ratio)

        def inv(y):
            return (1 - 2 * y) / (1 - y)

        require(inv(value) == ratio, "Bearing calibration")
        rows[name] = {
            "area_ratio": str(ratio),
            "squared_tangent_fraction": str(value),
            "inverse_at_plus_minus_0.005": [
                str(inv(value + h)) for h in (R(1, 200), -R(1, 200))
            ],
        }
    return rows


def run(ldc, archive=None):
    require(__debug__, "Native archive checks require Python assertions")
    prior = json.loads(INPUT.read_bytes())
    sample = json.loads(native.RAW.read_bytes())
    require(
        prior["material_sha256"] == digest(native.RAW)
        and prior["manifests_sha256"] == sample["manifests_sha256"],
        "Source digest",
    )
    if archive:
        actual = native.marked.clock.m.aperture(archive)
        require(json.loads(json.dumps(actual)) == sample, "Archive")
    survey = native.survey(sample)
    _, _, rings, rim, C, _, rejected = survey
    require(
        [list(x) for x in rings] == prior["faces"] and rejected == 14,
        "Certified component",
    )
    rows = readings(survey, ldc, prior)
    xs = [r[:, 1] for r in rows]
    x = xs[0]
    echo = sp.Matrix([x.dot(v) / x.dot(x) for v in xs])
    moments, basis, square = decode(*xs[:3], echo)
    require(square == 0 and basis.row_join(C).rank() == 3, "Cubic closure")
    # The other end was not used to fit the cubic. Predict its responses by
    # propagating the three measured vectors as a closed basis.
    shift = sp.Matrix([[0, 0, R(204, 729)], [1, 0, -R(954, 729)], [0, 1, 2]])
    for launch in (1, 3):
        x0 = rows[0][:, launch]
        v = (basis.T * basis).inv() * basis.T * x0
        p = [v, v - shift * v]
        for _ in range(5):
            p.append(2 * p[-1] - p[-2] - shift * p[-1])
        require(
            all(basis * z == r[:, launch] for r, z in zip(rows, p, strict=True)),
            "Predicted ports",
        )
    foil, alt = control(C, x)
    require(
        all(foil[i][:-1, :] == xs[i] for i in range(3)) and echo[:6] == alt[:6],
        "Earlier tie",
    )
    gap = alt[6] - echo[6]
    _, _, alt_square = decode(*xs[:3], alt)
    _, filt = polynomials()
    errors = [sum(abs(a) for a in filt) / d / 3 for d in (10**6, 10**8)]
    require(
        gap > R(2, 3 * 10**6) and errors[0] > alt_square > 2 * errors[1], "Sensitivity"
    )
    return {
        "release": prior["release"],
        "manifests_sha256": prior["manifests_sha256"],
        "inputs_sha256": {
            str(p.relative_to(HERE.parents[2])): digest(p)
            for p in [
                HERE / "DESIGN.md",
                INPUT,
                native.RAW,
                Path(native.__file__),
                HERE.parents[2] / "electric.py",
            ]
        },
        "ldc_sha256": {
            f: digest(ldc / "science/sphere_light" / f)
            for f in ("chart.py", "light.py")
        },
        "links": rim,
        "faces": rings,
        "initial_and_first_two_contrasts": [list(v) for v in xs[:3]],
        "rim_indices": [i for i, z in enumerate(x) if z],
        "rim_contrasts_3_through_6": [
            [v[i] for i, z in enumerate(x) if z] for v in xs[3:]
        ],
        "echo": list(echo),
        "moments": list(moments),
        "gram_determinant": (basis.T * basis).det(),
        "filter": list(filt),
        "squared_residual": square,
        "opposite_held_contrasts": [list(v[:, 3]) for v in rows[1:]],
        "control_echo": list(alt),
        "control_square": alt_square,
        "sixth_gap": gap,
        "filter_error_at_1e-6_and_1e-8": errors,
        "conditional_bearings": geometry(),
    }


if __name__ == "__main__":
    cli = ArgumentParser(description=__doc__)
    cli.add_argument("--archive", type=Path)
    cli.add_argument("--ldc", type=Path, default=LDC)
    cli.add_argument("--create", action="store_true")
    args = cli.parse_args()
    result = run(args.ldc, args.archive)
    payload = json.dumps(result, indent=2, default=str) + "\n"
    if args.create:
        with OUTPUT.open("x") as f:
            f.write(payload)
    require(OUTPUT.read_text() == payload, "Receipt drift")
    for key in (
        "echo",
        "moments",
        "gram_determinant",
        "squared_residual",
        "control_square",
        "sixth_gap",
        "filter_error_at_1e-6_and_1e-8",
    ):
        print(key, result[key])
