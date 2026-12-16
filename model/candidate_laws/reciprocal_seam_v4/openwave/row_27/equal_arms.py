"""Three aperture writes at two pairs of proposed equal material lengths."""

import json
from math import sqrt
from pathlib import Path

import numpy as np

from . import eleven_faces as faces

OUT = Path(__file__).with_suffix(".json")
TRIPLES = ("ABJ", "EDF")
PITCH = dict(A=(1, 0), B=(2, 0), J=(1, 1), E=(5, 0), D=(4, 0), F=(5, 1))


def material(name):
    s, z = PITCH[name]
    h = s % 2 + (2 * (s % 2) - 1) * z * (1 + sqrt(5)) / 2
    c = 1 / sqrt(5)
    return np.array(
        [s * sqrt((1 + c) / 2), h * sqrt((1 - c) / 2), z * sqrt((1 - c) / 2)]
    )


def read(triple, record):
    """v_i(q) = singles_i + q times the shared sqrt(2)-weighted face."""
    areas = np.array(record["areas"])
    ids = [record["faces"][name] for name in triple]
    slots = np.eye(len(areas))[ids].sum(axis=1)
    common = np.flatnonzero(areas == 2)
    shared = slots[:, common]
    if not np.all(shared == shared[0]) or shared[0].sum() != 1:
        raise ValueError("one common area-two face required")
    root = np.sqrt(areas) * slots[0] * (areas == 2)
    singles = slots * (areas == 1)
    if not np.array_equal(singles @ singles[0], [2, 1, 1]):
        raise ValueError("expected two unit faces and one overlap per arm")
    u = np.array(record["first_four"])[:3]
    # Receiver subtraction removes the common area-two component exactly.
    coeff = np.stack([singles[0], root]) @ u @ (singles[2] - singles[1])
    d = singles[0] - singles[1:]
    opposed = np.einsum("ij,tjk,ik->it", d, u, d)
    # Equal per dart before the reciprocal square-root area conversion.
    v = singles + 0.5 * root
    cross = (v[0] @ u @ v[1:].T).T
    displacement = np.stack([material(k) - material(triple[0]) for k in triple[1:]])
    return dict(
        homes=[record["homes"][k] for k in triple],
        slots=ids,
        material_square=np.sum(displacement**2, axis=1).tolist(),
        projected_square=np.sum(displacement[:, :2] ** 2, axis=1).tolist(),
        cross=cross.tolist(),
        normalized_difference=(
            cross[1] / cross[1, 0] - cross[0] / cross[0, 0]
        ).tolist(),
        difference_coefficients=coeff.tolist(),
        difference_determinant=float(np.linalg.det(coeff[1:])),
        opposed=opposed.tolist(),
        third_difference=float(opposed[1, 2] - opposed[0, 2]),
    )


def report():
    raw = json.loads(faces.OUT.read_text())
    return dict(
        signal=raw["both_signals_sha256"],
        rail=raw["rail_sha256"],
        first_three={key: read(key, raw) for key in TRIPLES},
    )


if __name__ == "__main__":
    OUT.write_text(json.dumps(report(), indent=2, allow_nan=False) + "\n")
