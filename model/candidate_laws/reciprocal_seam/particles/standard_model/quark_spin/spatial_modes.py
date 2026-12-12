"""Does the registered scalar clock itself resolve either additional doublet?"""

import json
from argparse import ArgumentParser
from hashlib import sha256

import numpy as np

from model.experiments.joined_seam.current_epoch import (
    CELL_SEAMS,
    oriented_cell_frames,
    spatial_clock,
)

from ....openwave.row_12.closed_components.measure import require
from .certify import characters
from .rotation import HERE, close, group


def scalar_dimensions(maps, mul, vertices, adjacency, antipodes):
    """Trace the slow spectral projector times every registered port permutation."""
    rows = np.arange(12)
    # P=(unit-J+(A-AJ)/sqrt(5))/4. Keep both coefficients over denominator 20.
    x = 5 * (np.eye(12, dtype=int) - antipodes)[rows, maps].sum(axis=1)
    y = (adjacency - adjacency @ antipodes)[rows, maps].sum(axis=1)
    a, b = characters(mul, vertices)
    out = {}
    for tag, d in (("spatial", b), ("weak", -b)):
        # Character on the tensor product. Denominator 40.
        r, s = x * a + 5 * y * d, x * d + y * a
        require(r @ s == 0, "irrational scalar multiplicity")
        count, rem = divmod(int(r @ r + 5 * (s @ s)), 120 * 40**2)
        require(rem == 0, "nonintegral multiplicity")
        out[tag] = count
    require(out == {"spatial": 2, "weak": 1}, "unexpected scalar dimension")
    return out


def run():
    path = HERE.parent / "quark_identity/algebra.json"
    record = json.loads(path.read_bytes())
    require(
        record["single"]["ranks_at_least"][-1]
        == record["repeated"]["ranks_at_least"][-1]
        == 36,
        "internal algebra",
    )
    charts = json.loads((HERE / "rotation.json").read_bytes())
    require(
        record["preparation"]["level1_manifest_sha256"] == charts["manifest_sha256"],
        "sphere",
    )
    maps, _, points, vertices, mul, *_ = group()
    A = np.zeros((12, 12), dtype=np.int64)
    for i, j in CELL_SEAMS:
        A[i, j] = A[j, i] = 1
    unit = np.eye(12, dtype=np.int64)
    laplace = 5 * unit - A
    J = (A @ A == 0).astype(int)  # Only the antipode has no two-step walk.
    require(
        np.array_equal(J @ J, unit) and np.all(J.sum(axis=1) == 1), "antipodal pairing"
    )
    close(J @ points, -points, "parity")
    lam = 5 - np.sqrt(5)
    close(
        np.linalg.eigvalsh(laplace),
        np.repeat([0, lam, 6, 5 + np.sqrt(5)], [1, 3, 5, 3]),
        "clock modes",
    )
    slow = points / 2
    close(slow @ slow.T, (unit - J + (A - A @ J) / np.sqrt(5)) / 4, "spectral kernel")
    close(slow.T @ laplace @ slow, lam * np.eye(3), "scalar restriction")
    require(np.all(abs(slow @ slow.T) > 0.1), "overlap connectivity")
    dims = scalar_dimensions(maps, mul, vertices, A, J)
    # Test all proper turns in the actual clock frame. L_i acts on vector modes.
    orbital = np.zeros((3, 3, 3), complex)
    for i in range(3):
        orbital[i, (i + 1) % 3, (i + 2) % 3] = -1j
        orbital[i, (i + 2) % 3, (i + 1) % 3] = 1j
    pauli = np.array([[[0, 1], [1, 0]], [[0, -1j], [1j, 0]], [[1, 0], [0, -1]]])
    split = sum(np.kron(L, s) for L, s in zip(orbital, pauli, strict=True))
    identity = np.eye(6)
    close(split, split.conj().T, "Hermitian")
    close(split @ split + split, 2 * identity, "two eigenvalues")
    close(np.linalg.eigvalsh(split), [-2, -2, 1, 1, 1, 1], "scalar control")
    for perm in maps:
        R = slow[perm].T @ slow
        for i in range(3):
            close(
                R @ orbital[i] @ R.T,
                np.einsum("i,ijk->jk", R[:, i], orbital),
                "axial vector",
            )
    close(np.kron(slow.T @ J @ slow, np.eye(2)), -identity, "inversion on slow states")
    # Bright mode at port zero is the direction points[0] in the slow frame.
    clock = spatial_clock(oriented_cell_frames()[0])
    require(clock["clock_quadratures_by_tick"][4] == (1, 0), "clock calibration")
    v = np.kron(points[0].reshape(3, 1), np.eye(2))
    close(v.conj().T @ split @ v, np.zeros((2, 2)), "bright diagonal")
    readings = []
    # Four local clock ticks. Added dimensionless scalar coefficients ±1/12 are controls.
    for coupling in [0, 1, -1]:
        phase = np.pi * coupling / 3
        u = (
            np.exp(2j * phase) * (identity - split) / 3
            + np.exp(-1j * phase) * (2 * identity + split) / 3
        )
        back = v.conj().T @ u @ v
        transfer = v.conj().T @ u.conj().T @ (identity - v @ v.conj().T) @ u @ v
        prob = 8 / 9 if coupling else 0
        close(transfer, prob * np.eye(2), "spin-blind exit")
        samples = []
        for rel in (1, 1j):
            amplitude = (np.eye(2) / np.sqrt(12) + rel * back / 2) / np.sqrt(2)
            effect = amplitude.conj().T @ amplitude
            p = effect.trace().real / 2
            close(effect, p * np.eye(2), "port zero")
            samples.append(round(float(p), 12))
        readings.append(
            {
                "extra_scalar_in_units_of_lambda_over_12": coupling,
                "orthogonal_slow_probability": "8/9" if coupling else "0",
                "port_zero_cosine_sine": samples,
            }
        )
    return {
        "release": record["release"],
        "level1_manifest_sha256": charts["manifest_sha256"],
        "internal_sha256": sha256(path.read_bytes()).hexdigest(),
        "chart_sha256": charts["chart_sha256"],
        "commuting_scalar_dimensions": dims,
        "native_clock_ticks": 4,
        "port": 0,
        "readings": readings,
    }


if __name__ == "__main__":
    cli = ArgumentParser(description=__doc__)
    cli.add_argument("--write", action="store_true")
    results = run()
    file = HERE / "spatial_modes.json"
    if cli.parse_args().write:
        file.write_text(json.dumps(results, indent=2) + "\n")
    else:
        require(results == json.loads(file.read_bytes()), "spatial reading changed")
    print(results["readings"])
