"""A five-port optical calibration with exact signed c2 pilots on Level 4."""

import argparse
import json
from fractions import Fraction as Q
from pathlib import Path

import numpy as np

from ...measure import Detector, EDGES, KAPPA, PORTS, Survey, receipt
from ...passive.measure import receiver
from ....shell import rotate

HERE = Path(__file__).resolve().parent
ECHO = HERE.parents[5] / "row_27/phase_source/stationary/revisit/readings.json"
K = int(KAPPA)
assert K == 18
ORDER = ["same_weak_light", "same_work"]


def pilots(det):
    """All five contact writes and all five face loops, in units of 45^(-n)."""
    faces = [det.faces[f] for f in PORTS]
    C = det.ch.C.astype(np.int64)
    loops = C[:, faces].toarray()
    assert np.array_equal(loops.T @ loops, 6 * np.eye(5))
    E = np.zeros_like(loops)
    for i, e in enumerate(EDGES):
        E[det.idx[tuple(sorted(e))], i] = 1
    w = np.rint(5 / det.ch.area("corners")).astype(int)
    np.testing.assert_allclose(w * det.ch.area("corners"), 5, rtol=0, atol=1e-14)
    assert all(w[i] == 5 for i in faces)
    curl = (C.T @ C).tocoo()
    coeff = (w[curl.row] * curl.data).astype(object)[:, None]
    B = (-3 * w[:, None] * (C.T @ np.column_stack([E, loops]))).astype(object)
    old = np.zeros_like(B)
    result = [old[faces]]
    for n in range(1, 25):
        result.append(B[faces] * Q(1, 45**n))
        new = 90 * B - 45**2 * old
        np.add.at(new, curl.row, -coeff * B[curl.col])
        old, B = B, new
    out = np.stack(result)
    return out[:, :, :5], out[:, :, 5:]


def solve(a, rhs):
    """Exact left calibration. A nonzero pivot is required at every step."""
    z = np.column_stack([a, rhs])
    n = len(a)
    for i in range(n):
        assert z[i, i]
        z[i] = z[i] / z[i, i]
        for j in range(n):
            if i != j:
                z[j] -= z[j, i] * z[i]
    ans = z[:, n:]
    assert np.array_equal(a @ ans, rhs)
    return ans


def positive(a):
    """Check strict positivity by exact Schur complements."""
    assert np.array_equal(a, a.T)
    pivots = []
    while len(a):
        p = a[0, 0]
        assert isinstance(p, Q) and p > 0
        pivots.append(float(p))
        a = a[1:, 1:] - a[1:, :1] * a[:1, 1:] / p
    return pivots


def calibrate(g, d, t):
    a = g[t - 8] @ g[8].T / (10 * K)
    b = g[t - 16] @ (2 * g[8] - g[16]).T / (20 * K)
    c = g[t - 16] @ (g[8] - g[16]).T / 5
    P, H, B = (solve(d[t], z) for z in (a, b, c))
    # Two columns remove all additional emissions at a known contact.
    for e in range(5):
        V = np.column_stack([g[t - 8, :, e], g[t - 16, :, e]])
        gram = V.T @ V
        positive(gram)
        assert np.array_equal(V @ solve(gram, V.T) @ V, V)
    return P, H, B


def sym(a):
    return (a + a.T) / 2


def certificate(P, H, B, t):
    # All three tests are affine in the diagonal-bank response coefficient.
    result = {}
    for c in (Q(-4, 9), Q(4, 9)):
        M = np.eye(5, dtype=int) + c * B
        signs = dict(reference=positive(sym(M)))
        if t == 18:
            signs["minus_H"] = positive(sym(-M.T @ H))
        else:
            signs["H"] = positive(sym(M.T @ H))
            signs["margin"] = positive(sym(M.T @ (14 * H - 15 * P)))
        result[str(c)] = signs
    return result


def slope(change):
    power = 2 * sym(np.asarray(change, float))
    return dict(total=float(np.trace(power)), modes=np.linalg.eigvalsh(power).tolist())


def read():
    det = Detector(Survey(4))
    rotate(det.s)
    archive = receipt(det.s)
    echo = json.loads(ECHO.read_bytes())
    cal = json.loads((HERE.parent / "readings.json").read_bytes())
    run = cal["run"]
    assert all(archive[k] == echo["run"][k] == v for k, v in run.items())
    assert det.digests == echo["ldc"]
    assert echo["order"][1:] == ORDER
    launchers = [receiver(det, i)["reader"] for i in range(5)]
    g, d = pilots(det)
    raw = np.asarray(echo["records"]["(8, 16)"]["weak"]["bins"]) / echo["scale"]
    scale = g[8, 0, 0] * (g[8, 0, 0] - g[16, 0, 0])
    c = (raw[0, 0, 24] - float(d[24, 0, 0])) / float(scale)
    assert abs(c) < 4 / 9
    reference = d[:, :2, 0].astype(float)
    reference[16:] += c * (g[:9, :2, 0] * (g[8, 0, 0] - g[16, 0, 0])).astype(float)
    np.testing.assert_allclose(raw[0, :, :25], reference.T, atol=2e-13, rtol=0)
    r = np.exp(-echo["loss"])
    records = {}
    for t in (18, 24):
        P, H, B = calibrate(g, d, t)
        checks = certificate(P, H, B, t)
        M = np.eye(5) + c * B.astype(float)
        rec = {}
        for i, name in enumerate(ORDER, 1):
            a, b = echo["edge_x"][i]
            assert abs(a + (16 if i == 1 else 1) * b) < 1e-11 and b > 0
            assert abs(-2.5 * (a + b) - cal["readings"][name]["work"]) < 2e-10
            Z = 0 if i == 1 else 15 * b
            Zr = a * r + 16 * b * r**16
            rec[name] = slope(M.T @ (Z * P - (Z + Zr) * H))
            # Independently stored arm sum for contact 0, launch 5, two receivers.
            prediction = (
                Z * g[t - 8, :2, 0] * g[8, 0, 0] / (2 * K)
                - (Z + Zr) * g[t - 16, :2, 0] * (2 * g[8, 0, 0] - g[16, 0, 0]) / (4 * K)
            )
            np.testing.assert_allclose(
                np.array(prediction, float), raw[i, :, t] - raw[0, :, t], atol=2e-13, rtol=0
            )
        records[str(t)] = dict(pivots=checks, readings=rec)
    # Store enough exact pilot entries to replay the calibration without the archive.
    pilot = {
        str(t): [[str(x) for x in row] for row in np.column_stack([g[t], d[t]])]
        for t in (2, 8, 10, 16, 18, 24)
    }
    return dict(run=run, readers=launchers, faces=list(PORTS), coefficient=float(c),
                pilots=pilot, results=records)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--verify", action="store_true")
    data = read()
    if parser.parse_args().verify:
        saved = json.loads((HERE / "readings.json").read_bytes())
        assert data.keys() == saved.keys()
        for t in ("18", "24"):
            for name in ORDER:
                a = saved["results"][t]["readings"].pop(name)
                b = data["results"][t]["readings"].pop(name)
                for key in ("total", "modes"):
                    np.testing.assert_allclose(a[key], b[key], atol=1e-15, rtol=0)
        assert data == saved
        print("Verified the five directional ports and both optical controls.")
    else:
        print(json.dumps(data, indent=2))
