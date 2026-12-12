"""Independent electric recurrence, all-port erasure and pointer probabilities."""

import json
from itertools import product
from pathlib import Path
import numpy as np

from ...row_23.pair_response import measure as native

HERE = Path(__file__).parent
PAIRS = [(10, 11), (26, 60), (65, 67)]
QUBITS = np.array(list(product([0, 1], repeat=3)))
Z = np.eye(2)
X = np.array([[1, 1], [1, -1]]) / np.sqrt(2)
BASIS = [X, X * [1, -1j], Z]


def charts():
    f, _, _ = native.preparation(native.LDC.resolve(), None)
    sites = np.array([f.chart.seams.tolist().index(list(p)) for p in PAIRS])
    C = f.C.toarray()
    A = f.A
    L = (C / A) @ C.T
    k, U = np.linalg.eigh(L)
    assert sum(k > 1e-8) == 26
    U = U[:, k > 1e-8]
    k = k[k > 1e-8]
    # Solve both Gauss and zero curl on the full charge inventory.
    D = np.zeros((80, len(C)))
    for j, (a, b) in enumerate(f.chart.seams):
        D[a, j] = 1
        D[b, j] = -1
    charge = np.zeros(80)
    charge[:9] = 1
    charge[[10, 26, 65]] = -3
    e = np.linalg.lstsq(
        np.vstack([D, C.T]), np.r_[charge, np.zeros(C.shape[1])], rcond=None
    )[0]
    return C, A, D, e, sites, k, U


def propagate(chart, t, n, m):
    C, A, D, e, sites, k, U = chart
    E = np.zeros((len(C), 8))
    phi = np.zeros((len(A), 8))
    angles = np.zeros(8)
    for period, mask in [
        (1, (1, 0, 0)),
        (t, (0, 0, 0)),
        (n - m, (0, 1, 0)),
        (m, (0, 1, 1)),
    ]:
        J = np.zeros_like(E)
        J[sites] = (QUBITS * mask).T * 3
        for _ in range(period):
            angles -= (J * (J + 2 * e[:, None] + E)).sum(axis=0) / 108
            phi -= C.T @ (E + J) / 3
            E += C @ (phi / A[:, None]) / 3
            assert np.max(abs(D @ E)) < 1e-11
    # Convert only the final recorded coordinates for the Gaussian overlap.
    nu = np.sqrt(k * (1 - k / 36))[:, None]
    x = U.T @ E / np.sqrt(k[:, None])
    p = (U.T @ C) @ (phi / A[:, None]) / np.sqrt(k[:, None])
    z = (nu * x + 1j * (p - k[:, None] * x / 6)) / np.sqrt(36 * nu)
    gram = z.T @ z.conj()
    loss = np.linalg.norm(z.T[:, None] - z.T[None, :], axis=2) ** 2 / 2
    return np.exp(-loss + 1j * (gram.imag + angles[:, None] - angles[None, :]))


def transfer():
    # Coherent copy, flag, coarse nonblank, phase correction and reset.
    # Address input columns are stay, move. Nonblank is never refined.
    J = native.J
    raw = J[:, 1:]
    assert np.allclose(J @ J, np.eye(3))
    blank = raw[0]
    other = J @ np.diag([1, 1, -1]) @ np.diag([0, 1, 1]) @ raw
    assert np.max(abs(other[1:])) < 1e-14
    assert np.allclose(blank, [2**-0.5] * 2)
    assert np.allclose(other[0], [2**-0.5, -(2**-0.5)])
    outcomes = []
    for b in product((0, 1), repeat=3):
        vals = np.ones(8)
        for j, k in enumerate(b):
            vals *= np.where(k, other[0], blank)[QUBITS[:, j]]
        outcomes.append(vals)
    return np.array(outcomes)


def registers(H):
    outcomes = transfer()
    tags = np.sign(outcomes)
    # Include 2^3 local flag outcomes. No signal is sent to the other pairs.
    masks = outcomes * tags
    corrected = H * (masks.T @ masks) / 8
    hidden = H * (outcomes.T @ outcomes) / 8
    assert np.allclose(corrected, H / 8)
    assert np.allclose(hidden, np.eye(8) / 8)
    return corrected, hidden


def report(rho):
    rows = {}
    for i, j, k in product(range(3), repeat=3):
        transform = np.kron(BASIS[i], np.kron(BASIS[j], BASIS[k]))
        p = (transform @ rho @ transform.conj().T).diagonal().real
        assert abs(p.sum() - 1) < 1e-12 and min(p) > -1e-12
        rows["XYZ"[i] + "XYZ"[j] + "XYZ"[k]] = (
            np.rint(p * 1e12).astype(np.int64).tolist()
        )
    return rows


def run():
    chart = charts()
    bank = {}
    for key in ("43/4/2", "43/2/1", "43/4/4", "15/4/2", "0/4/2"):
        H = propagate(chart, *map(int, key.split("/")))
        rho, hidden = registers(H)
        bank[key] = report(rho)
    return dict(
        unit=10**12,
        readers=[list(p) for p in PAIRS],
        ports=8,
        order="XYZ",
        banks=bank,
        forgotten=report(hidden),
    )


def signs(rows):
    """All 64 averages, using X for an unused station."""
    required = {"".join(x) for x in product("XYZ", repeat=3)}
    if set(rows) != required:
        raise ValueError("settings")
    out = []
    for axes in product("IXYZ", repeat=3):
        key = "".join(axes).replace("I", "X")
        probs = np.array(rows[key], dtype=np.int64)
        if (
            probs.shape != (8,)
            or min(probs) < 0
            or max(probs) > 10**12
            or abs(sum(probs) - 10**12) > 4
        ):
            raise ValueError("lost pointer result")
        value = probs @ (-1) ** (QUBITS @ np.array([int(x != "I") for x in axes]))
        out.append(int(value) * (-1 if axes[0] == "Y" else 1))
    return out


def score(rows, w):
    from fractions import Fraction

    d = signs(rows)
    exact = Fraction(-sum(a * b for a, b in zip(d, w, strict=True)), 8 * 10**12 * w[0])
    width = Fraction(sum(map(abs, w)), 8000000 * w[0])
    return [
        (10**9 * (exact - width)).__floor__() / 1e9,
        (10**9 * (exact + width)).__ceil__() / 1e9,
    ]


def receipt():
    from hashlib import sha256

    path = HERE / "comparison.json"
    source = json.loads(path.read_bytes())
    w = source["weights"]
    data = run()
    data.update(
        comparison_sha256=sha256(path.read_bytes()).hexdigest(),
        bounds={k: score(b, w) for k, b in data["banks"].items()},
        no_correction=score(data["forgotten"], w),
    )
    return data


if __name__ == "__main__":
    import argparse

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    p = HERE / "ports.json"
    data = receipt()
    if parser.parse_args().write:
        p.write_text(json.dumps(data, indent=2) + "\n")
    else:
        assert data == json.loads(p.read_bytes())
