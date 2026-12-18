"""Remove a weak component at home 0. Predict where its occupation is missing."""

from dataclasses import dataclass
from math import sqrt

import numpy as np
from scipy.sparse.linalg import expm_multiply

from ...reciprocal_seam_v5.base.cell import port_service
from ..reader import Band
from .experiment import REFERENCE_STEP
from .readout import trace


def axes(port):
    """Charge analyzer for each possible weak axis. Compare the chosen launch."""
    currents = np.asarray(port_service())
    weak = -currents[:, 3:, 3:]
    charges = np.zeros_like(currents)
    charges[:, :3, :3] = -np.eye(3) / 3
    charges[:, 3:, 3:] = weak
    # All axes are in the real linear span of the twelve booked currents.
    def flatten(a):
        return np.hstack([a.real.reshape(len(a), -1), a.imag.reshape(len(a), -1)])

    coefficients = np.linalg.lstsq(flatten(currents).T, flatten(charges).T, rcond=None)[0]
    if np.max(abs(flatten(currents).T @ coefficients - flatten(charges).T)) > 1e-10:
        raise ArithmeticError("Charge axis outside the booked current space")
    return [float(np.trace(p @ weak[port]).real) for p in weak]


def detect(law, t, label, duration):
    """Conditional deficits. Four equally likely attempted removals, every outcome kept."""
    n = t.shape[0] // 2
    b = law.matter(t, "weak", [label] * n)
    strength = law.blocks()["weak"][0] * abs(label)
    # Compute the negative spectral projector by a convergent inverse square
    # root on the full parity space. No initial position is assigned to a hole.
    norm2 = float(abs(t @ t).sum(axis=1).max())
    if not strength or norm2 / strength**2 >= 0.75:
        raise ValueError("Need a resolved negative band for this expansion")
    source = np.zeros((4*n, 4), complex)
    source[[0, 1, 2*n, 2*n+1], range(4)] = 1
    term = source
    total = source.copy()
    for j in range(1, 160):
        term = (term - b @ (b @ term) / strength**2) * ((2*j-1) / (2*j))
        total += term
        if np.linalg.norm(term) < 1e-14:
            break
    else:
        raise ArithmeticError("Projector series not resolved")
    removed = (source - b @ total / strength) / 2
    probability = float(np.sum(abs(removed)**2)) / 4
    if abs(probability - 0.5) > 1e-11:
        raise ArithmeticError("Incomplete removal instrument")

    def count(amplitudes):
        return (abs(amplitudes.reshape(2, n, 2, 4))**2).sum(axis=(0, 2, 3)) / (4*probability)

    # Use the Y parity basis, in which every attempt has probability 1/2.
    # Averaging the four projectors is basis independent. A failed removal
    # replaces the occupied direction by its normalized empty-port projection.
    combined = np.column_stack((removed, 2 * removed - source))
    evolved = expm_multiply(-1j * duration * b, combined)
    success = count(evolved[:, :4])
    failure = success - probability * count(evolved[:, 4:])
    return probability, count(removed), success, failure


def predict(t, shift, elapsed):
    """Independent formula from the transport modes and two measured intervals."""
    if shift.low <= 0 or elapsed.low < 0:
        raise ValueError("Unresolved frequency or time")
    mass = sum(shift) / 2
    duration = sum(elapsed) / 2
    eigen, modes = np.linalg.eigh(t.toarray())
    energy = np.hypot(mass, eigen)
    phase = np.exp(1j * energy * duration)
    receiver = np.zeros(len(eigen) // 2)
    for kernel in (phase, phase * eigen / energy, phase * mass / energy):
        amplitudes = modes @ (kernel[:, None] * modes[:2].conj().T)
        receiver += (abs(amplitudes.reshape(-1, 2, 2))**2).sum(axis=(1, 2)) / 4

    # Uniform over receiver subsets by the norm bounds on the projection
    # and propagator. The extra allowance covers numerical roundoff.
    dm = (shift.high - shift.low) / 2
    ds = (elapsed.high - elapsed.low) / 2
    uncertainty = 2*sqrt(2) * (dm * (elapsed.high + 1/(4*shift.low)) + ds * max(energy))
    return receiver, float(uncertainty + 1e-10)


@dataclass(frozen=True)
class Comparison:
    home: int
    start: float
    predicted: Band
    observed: float


def release(g, t, law, calibration, repeats=80):
    """Independent preparations, using the calibrated reference gate of the comparison."""
    if calibration["origin"] != 0:
        raise ValueError("Use the home 0 calibration")
    shift = calibration["blocks"]["weak"]["measurement"].shift
    _, _, step = trace(calibration["erased"], calibration["absolute_error"])
    forecast, error = predict(t, shift, step.scale(repeats))
    # No release readings enter the forecast.
    probability, start, observed, failure = detect(
        law, t, calibration["selection"].magnitude, REFERENCE_STEP * repeats)
    first = int(g["nb"][0, 0])
    second = int(g["nb"][first, (g["back"][0, 0]+1) % 3])

    def check(i):
        low, high = max(0., forecast[i] - error), min(1., forecast[i] + error)
        return Comparison(i, float(start[i]), Band(float(low), float(high)), float(observed[i]))

    return {"gates": repeats, "removal": probability, "failure": 1 - probability,
            "elapsed": step.scale(repeats), "launch_port": 0, "axis_overlaps": axes(0),
            "comparisons": [check(i) for i in (0, first, second)],
            "failure_deficits": {i: float(failure[i]) for i in (0, first, second)},
            "largest_error": float(np.max(abs(forecast - observed))), "allowance": error}
