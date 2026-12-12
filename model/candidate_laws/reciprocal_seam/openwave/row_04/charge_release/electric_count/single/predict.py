"""Predict a sign using one copy, with a separate all-directions bound."""

import argparse
from hashlib import sha256
import json
import math
from pathlib import Path

import numpy as np
from scipy.linalg import polar

from .. import count as c

HERE = Path(__file__).resolve().parent
DEGREE = 10


def analyzer(phi, W, U, n):
    u = np.exp(-1j * n * phi[:, None]) * U
    v, h = polar(np.sqrt(2) * np.column_stack((u.real, u.imag)))
    c.require(np.min(np.linalg.eigvalsh(h)) > 0.01, "unresolved quadrature")
    return v.T @ W, h


def sign_matrix(axis):
    return np.block([[axis.real, axis.imag], [-axis.imag, axis.real]])


def guess(weights, axis, readings):
    x = weights @ readings
    return 1 if x @ sign_matrix(axis) @ x >= 0 else -1


def uniform(h, p):
    # AM-GM on four eigenvalues. Allow 10^-6 on the determinant factor.
    contrast = math.sqrt(np.linalg.det(h)) - 1e-6
    ideal = 0.5 + contrast / 4
    lo = (math.sqrt(ideal * p) - math.sqrt((1 - ideal) * (1 - p))) ** 2
    q = 0.5 - math.sqrt(p * (1 - p))

    def down(v):
        return math.floor(v * 1e6) / 1e6

    return dict(
        match=p,
        contrast=down(contrast),
        ideal=down(ideal),
        any_axis=down(lo),
        reference_probability=down(q),
        bell_probability=down(q / 2),
        conditional=round(2 * p - 1, 6),
    )


def positive(z, axis):
    """Gaussian mass of x^T A x > 0 continued to a complex mean."""
    total = z @ z
    diff = z @ sign_matrix(axis) @ z
    a, b = (total + diff) / 4, (total - diff) / 4
    value = 0j
    for n in range(DEGREE + 1):
        for j in range(n + 1):
            # Beta(j+1,n-j+1) above half.
            prob = sum(math.comb(n + 1, k) for k in range(j + 1)) / 2 ** (n + 1)
            value += (
                prob * a**j * b ** (n - j) / (math.factorial(j) * math.factorial(n - j))
            )
    r = abs(a) + abs(b)
    error = math.exp(2 * r) * r ** (DEGREE + 1) / math.factorial(DEGREE + 1)
    return np.exp(-a - b) * value, error


def every_axis(u, L, M, Z):
    # Sign advantage is quadratic through degree two of the Poisson series.
    coeff = np.zeros((3, 3), complex)
    error = 0.0
    for i, j in np.ndindex(3, 3):
        z = u[:, i] + u[:, j].conj()
        r = np.vdot(z, z).real / 2
        t = z @ z / 2
        w = M[j, i] / Z
        # reference direction, then electric decision direction
        left = np.array([L[j].conj() @ P.T @ L[i] for P in c.PAULI[1:]])
        right = np.array([z @ sign_matrix(P) @ z / 2 for P in c.PAULI[1:]])
        coeff += w * np.exp(-t) * (0.25 + 3 * t / 16) * np.outer(left, right)
        error += (
            abs(w)
            * np.linalg.norm(L[i])
            * np.linalg.norm(L[j])
            * np.exp(2 * r)
            * r**3
            / 12
        )
    np.testing.assert_allclose(coeff.imag, 0, atol=1e-11)
    a = (coeff.real + coeff.real.T) / 2
    low, _, high = np.linalg.eigvalsh(a)
    error += 1e-7
    return dict(
        matrix=a.round(10).tolist(),
        allowance=math.ceil(error * 1e8) / 1e8,
        minimum=math.floor((0.5 + low - error) * 1e6) / 1e6,
        maximum=math.ceil((0.5 + high + error) * 1e6) / 1e6,
    )


def predict(weights, f, d, phase, n, kind):
    from .. import measure as m

    L = c.Q if kind != "raw" else c.Q * np.exp(-1j * phase[:, None])
    M, R, Z = m.src.prepare(d, L, kind == "marked")
    # Normalize the quadratures for the probability calculation. The sign cancels this gain.
    y = weights @ f.field[m.SENSORS] * np.sqrt(m.H / m.K)
    np.testing.assert_allclose(y @ y.T, np.eye(4), atol=1e-12)
    u = y @ (f.phase[:, None] ** n * d)
    rows = {"all": every_axis(u, L, M, Z)}
    for label, axis in zip("XYZ", c.PAULI[1:]):
        kernel = np.zeros((3, 3), complex)
        bound = 0
        for i, j in np.ndindex(3, 3):
            value, error = positive(u[:, i] + u[:, j].conj(), axis)
            kernel[i, j] = value * M[j, i]
            bound += (
                error * abs(M[j, i]) * np.linalg.norm(L[i]) * np.linalg.norm(L[j]) / Z
            )
        plus = L.T @ kernel @ L.conj() / Z
        joint = R.T / Z
        np.testing.assert_allclose(plus, plus.conj().T, atol=1e-12)
        c.require(bound < 1e-14, "truncation")
        pr = (np.eye(2) + axis.T) / 2
        table = np.array(
            [
                [np.trace(a @ b).real for b in (plus, joint - plus)]
                for a in (pr, np.eye(2) - pr)
            ]
        )
        c.require(table.min() > 0, "negative count")
        rows[label] = dict(
            success=round(np.trace(table), 8),
            blind=round(max(table.sum(axis=1)), 8),
            joint=table.round(9).tolist(),
            tail=float(f"{bound:.3g}"),
        )
    return rows


def run(manifest):
    from .. import measure as m

    f, d, angle, info = m.src.source(manifest)
    raw = m.RECORD.read_bytes()
    r = json.loads(raw)
    c.require(info["manifest_sha256"] == r["manifest_sha256"], "different run")
    result = c.run(r)["banks"]["registered"]
    phi, W, U = c.calibrate(r["calibration"]["differences"])
    rows = []
    for n in m.STARTS:
        a, h = analyzer(phi, W, U, n)
        packet = next(
            t
            for t in result["records"]
            if t["input"] == "corrected"
            and t["start"] == n
            and t["packet"] == "forward"
        )
        results = {
            key: predict(a, f, d, angle, n, key)
            for key in (("corrected", "raw", "marked") if n == 150 else ("corrected",))
        }
        rows.append(dict(start=n, bounds=uniform(h, packet["lower"]), results=results))
    return dict(
        source=sha256(raw).hexdigest(),
        release=r["release"],
        manifest_sha256=r["manifest_sha256"],
        seed=r["seed"],
        plan=sha256((HERE / "DESIGN.md").read_bytes()).hexdigest(),
        degree=DEGREE,
        records=rows,
    )


if __name__ == "__main__":
    from .. import measure as m

    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--write", action="store_true")
    p.add_argument("--offline", action="store_true")
    args = p.parse_args()
    result = run(None if args.offline else m.src.native.MANIFEST)
    out = HERE / "guesses.json"
    if args.write:
        with out.open("x") as stream:
            stream.write(json.dumps(result, indent=2) + "\n")
    else:
        c.require(result == json.loads(out.read_bytes()), "prediction mismatch")
    for row in result["records"]:
        print(row["start"], row["bounds"])
        for kind, bank in row["results"].items():
            print(
                kind,
                [(z["success"], z["blind"]) for z in bank.values() if "success" in z],
            )
