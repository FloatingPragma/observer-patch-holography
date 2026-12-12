"""Colour averaging with finite material words and a test on archived weak pairs."""

import argparse
from hashlib import sha256
import json
from math import comb, sqrt
from pathlib import Path

import numpy as np

from model.experiments.joined_seam.current_epoch import PAULI, oriented_cell_frames

HERE = Path(__file__).resolve().parent
LAW = HERE.parents[2]
RUN = LAW / "runs/level202-r3000"
RELEASE = "20261203-electric-seams-v1"
SUMMARY = "7c3146d2a161a46232ed1e37c3e68caa32a83ab7a130f6467454d699a5d6dacc"
SIGMA = np.array(PAULI, complex)
MAX_Z2 = (5 + sqrt(5)) / 10


def close(a, b):
    np.testing.assert_allclose(a, b, atol=2e-12, rtol=0)


def frames():
    for frame in oriented_cell_frames():
        v = np.array(frame, float).T
        yield v / np.linalg.norm(v, axis=1)[:, None]


def primitive(n, m):
    """Two signed pulses of the booked material detector on all five levels."""
    x, y, z = n
    cross = np.array([[0, -z, y], [z, 0, -x], [-y, x, 0]])
    p = (np.eye(3) - np.outer(n, n) - 1j * cross) / 2
    q = (np.eye(2) + np.einsum("i,ijk->jk", m, SIGMA)) / 2
    u = np.eye(5, dtype=complex)
    u[:3, :3] += np.expm1(1j * np.pi / 6) * p
    u[3:, 3:] += np.expm1(-1j * np.pi / 6) * q
    return u, u.conj().T


def projection(a):
    result = np.zeros_like(a, dtype=complex)
    result[:3, :3] = np.trace(a[:3, :3]) / 3 * np.eye(3)
    result[3:, 3:] = a[3:, 3:]
    return result


def twirl():
    """Return the positive ensemble's superoperator on row-major matrix units."""
    n, m = frames()
    pulses = [primitive(v, w)[0] for v, w in zip(n, m, strict=True)]
    antipodes = np.argmin(n @ n.T, axis=1)
    close(n[antipodes], -n)
    close(m[antipodes], -m)
    half_turns = []
    for i, j in enumerate(antipodes):
        if i < j:
            d = np.linalg.matrix_power(pulses[i] @ pulses[j], 6)
            expected = -np.eye(5)
            expected[:3, :3] += 2 * np.outer(n[i], n[i])
            close(d, expected)
            half_turns.append(d)
    words = [x @ y for x in half_turns for y in half_turns if x is not y]
    close(len(words), 30)
    for word in words:
        close(word[3:, 3:], np.eye(2))
    u = sum(np.kron(a, a.conj()) for a in words) / len(words)
    identity = np.eye(25)
    channel = ((identity + 15 * u) / 16) @ ((19 * identity + 125 * u) / 144)
    for matrix_unit in identity:
        close(channel @ matrix_unit, projection(matrix_unit.reshape(5, 5)).ravel())
    return channel


def material():
    channel = twirl()
    n, m = frames()
    close(max(m[:, 2] ** 2), MAX_Z2)
    for v, w in zip(n, m, strict=True):
        plus, minus = primitive(v, w)
        current = (channel @ ((plus - minus) / 1j).ravel()).reshape(5, 5)
        close(np.linalg.eigvalsh(current), [-1, 0, 1 / 3, 1 / 3, 1 / 3])
        close(np.trace(current[3:, 3:]), -1)
        pulse = (channel @ plus.ravel()).reshape(5, 5)
        visibility = abs(pulse[0, 0]) ** 2
        close(visibility, (5 + 2 * sqrt(3)) / 9)
    return {
        "signed_port_pairs": 12,
        "ordered_words_in_one_average": 30,
        "matrix_units_checked": 25,
        "projected_generator_eigenvalues": ["-1", "0", "1/3", "1/3", "1/3"],
        "averaged_colour_pulse_modulus_squared": "(5+2 sqrt(3))/9",
    }


def signs(axis, shares):
    """Opposite-sign probabilities in the corrected idle arm, links discarded."""
    close(np.linalg.norm(axis), 1)
    if shares[0] == shares[1]:
        return (1 + np.eye(3)) / 2
    return (1 + np.outer(axis, axis)) / 2


def deposited():
    summary = (RUN / "signed-detector-summary.json").read_bytes()
    if sha256(summary).hexdigest() != SUMMARY:
        raise ValueError("Detector receipt changed")
    receipt = json.loads(summary)
    binary = RUN / "signed-detector-counts.npz"
    if (
        receipt["release"] != RELEASE
        or sha256(binary.read_bytes()).hexdigest() != receipt["bin_sha256"]
    ):
        raise ValueError("Unrecognized acquisition")
    with np.load(binary, allow_pickle=False) as data:
        counts = data["formed_idle"]
    if (
        counts.shape != (3, 3, 3)
        or (counts < 0).any()
        or (counts[:, :, 1:] > counts[:, :, :1]).any()
    ):
        raise ValueError("Invalid formed pair counts")
    for i, axis in enumerate("XYZ"):
        close(counts[i, i], receipt["formed_idle_equal_axis"][axis])
    return counts, receipt


def upper_tail(n, k, prob):
    return sum(comb(n, i) * prob**i * (1 - prob) ** (n - i) for i in range(k, n + 1))


def common_rotation(histogram):
    """Unknown common change of weak basis, using each active formation mouth."""
    _, axes = frames()
    weights = np.array(histogram, float)
    if weights.shape != (12,) or weights.min() < 0 or weights.sum() <= 0:
        raise ValueError("Invalid mouth counts")
    moment = (axes.T * weights) @ axes / weights.sum()
    close(np.trace(moment), 1)
    top = np.linalg.eigvalsh(moment)[-1]
    # Independent orientation-free certificate using only the six line counts.
    opposite = np.argmin(axes @ axes.T, axis=1)
    lines = [int(weights[i] + weights[j]) for i, j in enumerate(opposite) if i < j]
    concentration = sum(i * i for i in lines) / weights.sum() ** 2
    tr2 = (1 + 4 * concentration) / 5
    close(np.trace(moment @ moment), tr2)
    ceiling = (1 + sqrt(max(0, 6 * tr2 - 2))) / 3
    if top > ceiling + 1e-12:
        raise ArithmeticError("Inconsistent second moments")
    return {
        "line_counts": lines,
        "max_mean_square": float(f"{top:.12g}"),
        "all_opposite_bound": float(f"{((1 + top) / 2) ** weights.sum():.12g}"),
        "bound_using_only_line_counts": float(
            f"{min(1, (1 + ceiling) / 2) ** weights.sum():.12g}"
        ),
    }


def comparison():
    counts, receipt = deposited()
    archive = json.loads((HERE / "archive.json").read_bytes())
    if (
        archive["formed_idle"] != counts.tolist()
        or archive["counts_sha256"] != receipt["bin_sha256"]
        or archive["tables_sha256"]["rows.u8"] != receipt["rows_sha256"]
    ):
        raise ValueError("Source, receiver and partner disagree")
    mouths = np.array(archive["zz_by_active_formation_mouth"])
    close(mouths.sum(axis=0), counts[2, 2, [0, 2]])
    n, _, k = map(int, counts[2, 2])
    axis = np.array([0, 0, 1])
    calibrated = signs(axis, (0, 1))
    close(calibrated, signs(axis, (1, 3)))
    close(calibrated, signs(axis, (180, 181)))
    _, m = frames()
    cap = (1 + MAX_Z2) / 2
    close(max(signs(v, (0, 1))[2, 2] for v in m), cap)
    if k != n:
        raise ValueError("Revisit the perfect-score comparison")
    # Post hoc common-population control, allowing partial dephasing.
    alpha = (1 - MAX_Z2) / (1 + MAX_Z2)
    bound = 1.0
    for i in (0, 1):
        ni, _, ki = map(int, counts[i, i])
        bound *= (1 + n * alpha / ni) ** (ki - ni)
    return {
        "release": RELEASE,
        "run": RUN.name,
        "rows_sha256": receipt["rows_sha256"],
        "counts_sha256": receipt["bin_sha256"],
        "counts_axes": receipt["formed_idle_axes"],
        "counts": counts.tolist(),
        "material": material(),
        "opposite_probabilities_XYZ": {
            "one_fixed_port_per_trial_ZZ_max": cap,
            "equal_shifts_diagonal": np.diag(signs(axis, (1, 1))).tolist(),
            "unequal_on_Z_diagonal": np.diag(calibrated).tolist(),
        },
        "primitive_upper_tail": upper_tail(n, k, cap),
        "active_mouth_common_rotation": common_rotation(mouths[:, 0]),
        "common_population_partial_dephasing_bound": bound,
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    path = HERE / "result.json"
    result = comparison()
    if args.write:
        path.write_text(json.dumps(result, indent=2) + "\n")
    elif json.loads(path.read_text()) != result:
        raise SystemExit("Result differs")
    print(json.dumps(result, indent=2))
