"""Detect the passage of a neutral packet and weigh both bands against two reference arms."""

import argparse
import json
from math import asin, comb, log, pi, sqrt, tau
from pathlib import Path

import numpy as np
from scipy.sparse import eye
from scipy.sparse.linalg import expm_multiply

from ..receipts import matches
from ..row_29.finite_pulse import STEP, edge, sides
from ..row_29.wave_clock import tangent
from .matter_band import CARRIER, bloch_columns, material_generator


OUT = Path(__file__).with_name("matter-transport.json")
PACKET_SHOTS = 65536
RAMSEY_SHOTS = 262144


def band_spinor(size, j, l, sign):
    """Prepare a Bloch mode with fixed first-sublattice phase on the named band."""
    f = 1 + np.exp(-1j * tau * j / size) + np.exp(-1j * tau * l / size)
    if abs(f) < 1e-10 or sign not in (-1, 1):
        raise ValueError("A resolved upper or lower band is required for this source")
    return np.array([1., -sign * f.conjugate() / abs(f)]) / sqrt(2), sign * abs(f) / 2


def packet(size, transverse, sign):
    # Symmetric binomial aperture in longitudinal momentum, centred at 2/3 of a turn.
    # Its phases focus the initial A reading on the middle strip.
    center = size // 2
    order = 8
    modes = np.arange(2 * size // 3 - order // 2, 2 * size // 3 + order // 2 + 1)
    coefficients, frequencies = [], []
    initial = np.zeros(2 * size**2, dtype=complex)
    for k, j in enumerate(modes):
        spinor, frequency = band_spinor(size, j, transverse, sign)
        weight = comb(order, k) / sqrt(comb(2 * order, order))
        pair = weight * spinor
        initial += np.exp(-1j * tau * j * center / size) * (bloch_columns(size, j, transverse) @ pair)
        coefficients.append(pair)
        frequencies.append(frequency)
    return initial, np.array(coefficients), np.array(frequencies)


def samples(rng, probabilities, shots):
    """Count every draw against a 32-bit cumulative probability ruler."""
    probabilities = np.asarray(probabilities)
    if np.min(probabilities) < -1e-12 or abs(probabilities.sum() - 1) > 2e-10:
        raise ValueError("Incomplete terminal distribution")
    boundaries = np.rint(np.cumsum(probabilities) * 2**32).astype(np.int64)
    draws = rng.integers(0, 2**32, size=shots, dtype=np.int64)
    return np.bincount(np.searchsorted(boundaries[:-1], draws, side="right"), minlength=len(probabilities))


def packet_readings(size=48):
    rng = np.random.default_rng(300481)
    shifted = material_generator(size) - CARRIER * eye(2 * size**2, format="csr")
    strip = tau * (np.arange(size) - size // 2) / size
    panels = {}
    # Signed sine of the receiving strip is a bounded position meter on the circle.
    # The two-sided Hoeffding radius covers all twelve mean readings with 99% confidence.
    waits = (0, 8, 16)
    radius = sqrt(2 * log(2 * 4 * len(waits) / 0.01) / PACKET_SHOTS) + size / 2**32
    for label, transverse, sign in (("upper", 0, 1), ("lower", 0, -1), ("flat", size // 2, 1),
                                     ("ordinary", 0, 1)):
        initial, coeff, energies = packet(size, transverse, sign)
        if label == "ordinary":
            # The native primary is quiet on every one-upper/vacant word.
            states = [initial] * len(waits)
            energies[:] = 0
        else:
            states = expm_multiply(-1j * shifted, initial, start=0, stop=16, num=3, traceA=0)
        predictions = []
        for wait, state in zip(waits, states, strict=True):
            position_law = (abs(state.reshape(size, size, 2))**2).sum(axis=(1, 2))
            # The first circular moment couples neighbouring longitudinal phases.
            overlaps = np.sum(coeff[1:].conjugate() * coeff[:-1], axis=1)
            predicted = (overlaps @ np.exp(1j * wait * np.diff(energies))).imag
            if abs(position_law @ np.sin(strip) - predicted) > 2e-12:
                raise ValueError("The band forecast misses propagation on the actual material links")
            counts = samples(rng, position_law, PACKET_SHOTS)
            measured = counts @ np.sin(strip) / PACKET_SHOTS
            if abs(measured - predicted) > radius:
                raise ValueError("The held strip readings miss the packet prediction")
            predictions.append({"exposure": wait, "strip_counts": counts.tolist(),
                                "predicted_sine_position": round(float(predicted), 8),
                                "measured_sine_position": round(float(measured), 8)})
        panels[label] = predictions
    return {"size": size, "launch_strip": size // 2, "issued_per_bank": PACKET_SHOTS,
            "simultaneous_99_radius_upper": float(np.ceil(1e8 * radius) / 1e8), "panels": panels}


def reference_readings():
    """Read relative spectral lines against a parked neutral and an active valley preparation."""
    size = 12
    dimension = 2 * size**2
    centered = material_generator(size) - CARRIER * eye(dimension, format="csr")
    # This independent preparation is dark on B by cancellation of three translated A records.
    valley = bloch_columns(size, 4, -4)[:, 0]
    if np.linalg.norm(centered @ valley) > 2e-12:
        raise ValueError("The reference on the active screen changes its envelope")
    waits = 2.**np.arange(-4, 4)
    rng = np.random.default_rng(300122)
    # All quadratures, two momenta, two bands and both reference settings.
    banks = 2 * len(waits) * 2 * 2 * 2
    click_error = sqrt(log(2 * banks / 0.01) / (2 * RAMSEY_SHOTS)) + 1 / 2**32
    angle_error = asin(2 * sqrt(2) * click_error)
    records = []
    for j in (6, 8):
        for sign in (-1, 1):
            spinor, relative = band_spinor(size, j, 0, sign)
            initial = bloch_columns(size, j, 0) @ spinor
            amplitudes = [np.vdot(initial, expm_multiply(-1j * t * centered, initial, traceA=0))
                          * np.exp(-1j * CARRIER * t) for t in waits]
            for label, reference_energy in (("parked", 0), ("active_valley", CARRIER)):
                clicks = []
                previous = 0.
                for t, amplitude in zip(waits, amplitudes, strict=True):
                    visibility = amplitude.conjugate() * np.exp(-1j * reference_energy * t)
                    if abs(abs(visibility) - 1) > 2e-12:
                        raise ValueError("Source inverse leaves a resolvable spatial output")
                    xy = np.clip((1 + np.array([visibility.real, visibility.imag])) / 2, 0, 1)
                    pair = [int(samples(rng, [p, 1 - p], RAMSEY_SHOTS)[0]) for p in xy]
                    clicks.append(pair)
                    x, y = 2 * np.asarray(pair) / RAMSEY_SHOTS - 1
                    angle = np.arctan2(y, x)
                    angle += tau * round((2 * previous - angle) / tau)
                    if abs(angle - 2*previous) > (27 * t + angle_error if t == waits[0] else 3*angle_error):
                        raise ValueError("Ramsey winding falls outside the measured interval")
                    previous = angle
                estimate = previous / waits[-1]
                low, high = estimate - angle_error / waits[-1], estimate + angle_error / waits[-1]
                if not low <= CARRIER + relative - reference_energy <= high:
                    raise ValueError("Common-reference phase misses the independently predicted energy")
                records.append({"longitudinal_index": j, "band_sign": sign, "reference": label,
                                "xy_clicks": clicks, "frequency_interval":
                                [float(np.floor(low * 1e7) / 1e7), float(np.ceil(high * 1e7) / 1e7)]})
    return {"size": size, "issued_per_quadrature": RAMSEY_SHOTS, "exposures": waits.tolist(), "lines": records}


def complementary_field():
    """Compare the squared A-sublattice operator with the face response at every translated site."""
    size = 9
    h = material_generator(size)
    _, faces, edges = tangent(size)
    index = {e: k for k, e in enumerate(edges)}
    boundary = np.zeros((len(edges), len(faces)), dtype=int)
    for column, face in enumerate(faces.values()):
        for a, b in sides(face):
            boundary[index[edge(a, b)], column] = 1 if a < b else -1
    # Each A and B pair has at most one undirected seam. Only inter-sublattice terms enter.
    exchange = (-2 * h[::2, 1::2]).toarray()
    if not np.array_equal(exchange @ exchange.T + boundary.T @ boundary, 9 * np.eye(size**2)):
        raise ValueError("Material and face stencils fail their complementary relation")
    return {"period": size, "verified_columns": len(faces), "field_step": str(STEP),
            "four_times_squared_matter_frequency_plus_face_eigenvalue": 9}


def report():
    return {"packet": packet_readings(), "spectral_references": reference_readings(),
            "independent_field_stencil": complementary_field()}


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--verify", action="store_true")
    args = cli.parse_args()
    result = report()
    if args.verify:
        if not matches(OUT, result):
            raise SystemExit("Different packet, spectral reference or field control")
        print("Verified strip arrivals, both independent frequency references and the field comparison.")
    else:
        print(json.dumps(result, indent=2))
