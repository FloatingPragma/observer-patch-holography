"""Spatial rotations on the returned material, spin references and a higher-spin doublet."""
import numpy as np
from scipy.linalg import expm
from scipy.spatial.transform import Rotation

from model.candidate_laws.mamenas_visser import candidate as law
from model.experiments.mamenas_visser_family_measurements.gauge_symmetry.__main__ import actions


def generators(twice_spin):
    j = twice_spin / 2
    m = j - np.arange(twice_spin + 1)
    ladder = np.diag(np.sqrt((j - m[1:]) * (j + m[1:] + 1)), k=1)
    return np.array([(ladder + ladder.T) / 2, (ladder - ladder.T) / (2j), np.diag(m)])


def spin_turn(angle, axis, matrices):
    return expm(-1j * angle * np.einsum("a,aij->ij", axis, matrices))


def axis_angle(matrix):
    xyz = Rotation.from_matrix(matrix).as_rotvec()
    angle = np.linalg.norm(xyz)
    if angle < 1e-12:
        return 0.0, np.array([0., 0., 1.])
    axis = xyz / angle
    if abs(angle - np.pi) < 1e-12:
        if axis[np.flatnonzero(abs(axis) > 1e-10)[0]] < 0:
            axis = -axis
        angle = np.pi
    return angle, axis


def preparations(material):
    elements = [(p.tolist(), r, *axis_angle(r)) for p, r, _ in actions()]
    if len(elements) != 60:
        raise ValueError("Incomplete rotation group")
    degrees = (1, 3, 11)
    spins = {n: generators(n) for n in degrees}
    series = {n: np.array([spin_turn(a, v, g) for _, _, a, v in elements]) for n, g in spins.items()}
    character = np.array([2 * np.cos(a / 2) for _, _, a, _ in elements])
    # Both lifts give the same summand for an odd twice-spin. This is the
    # central character projection, evaluated before its prepared copies are drawn.
    projector = 2 * np.einsum("g,gij->ij", character, series[11]) / 60
    if not np.allclose(projector, projector.conj().T, rtol=0, atol=1e-11):
        raise ArithmeticError("High-spin projector is not Hermitian")
    if not np.allclose(projector @ projector, projector, rtol=0, atol=1e-11) or abs(np.trace(projector) - 2) > 1e-11:
        raise ArithmeticError("The spin-11/2 control requires one fundamental doublet")
    sources = {"spin_half": (1, np.eye(2) / 2), "spin_three_halves": (3, np.eye(4) / 4),
               "higher_spin_doublet": (11, projector / 2)}
    direction = law.port_vectors()[0][0]
    direction = direction / np.linalg.norm(direction)
    hold_angle = np.pi / 5
    held = Rotation.from_rotvec(hold_angle * direction).as_matrix()
    records = {}
    for key, (n, density) in sources.items():
        values = np.einsum("ij,gji->g", density, series[n]).real
        hold = np.trace(density @ spin_turn(hold_angle, direction, spins[n])).real
        records[key] = (np.column_stack([values, -values]), float(hold))
    vector = np.array([np.vdot(material, r @ material).real for _, r, _, _ in elements])
    records["returned_material"] = (np.column_stack([vector, vector]), float(np.vdot(material, held @ material).real))
    menu = [{"permutation": p, "angle_degrees": round(float(np.rad2deg(angle))),
             "character": round(float(c), 14)} for (p, _, angle, _), c in zip(elements, character, strict=True)]
    return menu, records
