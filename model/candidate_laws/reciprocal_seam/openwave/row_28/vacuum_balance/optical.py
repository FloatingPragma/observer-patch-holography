"""One-record prediction using optical loop records and the observed pair phase."""

from argparse import ArgumentParser
from hashlib import sha256
import json
from pathlib import Path
import math
import numpy as np
import sympy as sp

HERE = Path(__file__).resolve().parent
PROBE = HERE.parent / "optical_area/readings.json"
EPS = 1e-8


def calibrate(loops):
    """Invert only the signed pulse counts. Verify the reserved launches."""
    endpoints = loops["seam_endpoints"]
    paths = loops["signed_loops_by_face"]
    C = np.zeros((len(endpoints), len(paths)), dtype=int)
    for j, terms in enumerate(paths):
        for e, sign in terms:
            C[e, j] = sign
    fit = loops["fit_faces"]
    counts = np.array(loops["fit_change_in_counter_divisions_seams_by_launch"])
    K = C.T @ C
    system = -np.einsum("ef,fj->ejf", C, K[:, fit]).reshape(-1, len(paths))
    rows = loops["training_scalar_indices"]
    inv = sp.Matrix(system[rows]).inv()
    err = max(sum(abs(x) for x in inv.row(i)) for i in range(len(paths))) / 2_000_000
    w = inv @ sp.Matrix(counts.ravel()[rows]) / 1_000_000
    corners = []
    for x in w:
        allowed = [k for k in range(1, 241) if abs(x - sp.Rational(2, 3 * k)) <= err]
        if len(allowed) != 1:
            raise ValueError("ambiguous count")
        corners.extend(allowed)
    if sum(corners) != 240 or loops["division"] != 1e-6:
        raise ValueError("corner budget or pulse scale")
    # Each digitized read is within half a division of the predicted one.
    operator = (
        sp.Matrix(C)
        * sp.diag(*(sp.Rational(2, 3 * k) for k in corners))
        * sp.Matrix(C.T)
    )
    for key in ("fit", "held"):
        predicted = -operator * sp.Matrix(C[:, loops[key + "_faces"]]) * 1_000_000
        actual = sp.Matrix(loops[key + "_change_in_counter_divisions_seams_by_launch"])
        if max(map(abs, predicted - actual)) > sp.Rational(1, 2):
            raise ValueError("inconsistent pulse")
    return corners, np.array(operator, float)


def ratios(operator):
    # The positive singular subspace of the measured loop map.
    lam, u = np.linalg.eigh(operator)
    active = lam > 1e-9
    if np.sum(active) != 26 or np.max(lam) > 1:
        raise ValueError("outside response domain")
    phi = 2 * np.arcsin(np.sqrt(lam[active]) / 2)
    weight = u[:, active] ** 2 * np.tan(phi / 2)
    return weight.sum(axis=1), weight @ (1 / np.tanh(21 * phi / 2))


def read(bank, a, b):
    m = np.array(list(bank.values()), float)[:, 1, :]
    if np.max(np.ptp(m, axis=0)) > 1e-14:
        raise ValueError("spectator dependence at first read")
    z = complex(*(2 * m.mean(axis=0) - 1))
    if abs(z) <= 6 * EPS:
        return {"verdict": "inconclusive"}
    theta = math.atan2(z.imag, z.real)
    d = 6 * EPS / abs(z)
    if not d < theta < math.pi - d:
        raise ValueError("phase calibration")
    ground = [(theta - d) * (a - 1e-10), (theta + d) * (a + 1e-10)]
    floor = (theta - d) * (b - 1e-10)
    obs = [-math.log(abs(z) + 3 * EPS), -math.log(abs(z) - 3 * EPS)]
    result = "inconclusive"
    if obs[1] < floor:
        result = "below thermal floor"
    if obs[0] > ground[1] or obs[1] < ground[0]:
        result = "outside ground prediction"
    return {
        "verdict": result,
        "ground": ground,
        "min_thermal": floor,
        "observed": obs,
        "exclusion_margin": floor - obs[1],
    }


def run():
    data = json.loads((HERE / "readings.json").read_text())
    raw = PROBE.read_bytes()
    survey = json.loads(raw)
    if survey["archive_sha256"] != data["archive_sha256"]:
        raise ValueError("different carrier")
    loops = survey["electric_readings"]
    k, op = calibrate(loops)
    ground, thermal = ratios(op)
    results = []
    for row in data["pairs"]:
        i = loops["seam_endpoints"].index(row["owners"])
        r = {"owners": row["owners"]}
        for name in ("registered", "thermal", "step_quarter"):
            r[name] = read(row[name]["hit_probabilities"], ground[i], thermal[i])
        r["marked"] = read({"lost": [[0.5, 0.5]] * 2}, ground[i], thermal[i])
        results.append(r)

    def clean(val):
        if isinstance(val, dict):
            return {k: clean(v) for k, v in val.items()}
        if isinstance(val, list):
            return list(map(clean, val))
        if isinstance(val, float):
            return round(float(val), 12)
        return val

    return clean(
        {"optical_sha256": sha256(raw).hexdigest(), "corners": k, "rows": results}
    )


if __name__ == "__main__":
    p = ArgumentParser(description=__doc__)
    p.add_argument("--write", action="store_true")
    args = p.parse_args()
    out = run()
    dst = HERE / "optical.json"
    if args.write:
        with dst.open("x") as f:
            json.dump(out, f, indent=2)
            f.write("\n")
    elif json.loads(dst.read_text()) != out:
        raise ValueError("changed calibration")
    for row in out["rows"]:
        print(
            row["owners"],
            row["registered"],
            row["thermal"]["verdict"],
            row["step_quarter"]["verdict"],
        )
