"""Resolve the signed response to every local charge kick on two flat modes."""

import numpy as np

from . import extent, onset_scale

HOLD = 7
ERROR = 1e-6


def sharp(s, at):
    order = np.argsort(at)
    return np.stack(
        [abs(s.evolve(3, x)[order]) ** 2 for x in np.eye(len(at))[order]], axis=1
    )


def kicks(s, at, x, sites, sweeps):
    result = []
    for sign in (-1j, 1j):
        outputs = []
        for site in sites:
            y = x.astype(complex)
            y[at == site] *= sign
            outputs.append(abs(s.evolve(3 * sweeps, y)[np.argsort(at)]) ** 2)
        result.append(np.stack(outputs, axis=1))
    return np.array(result)


def decode(calibration, probabilities):
    minus, plus = np.asarray(probabilities)
    n = len(minus)
    z = (
        0.5
        + np.array(calibration)
        - n / 4 * (minus + plus)
        + 1j * n / 4 * (minus - plus)
    )
    if np.linalg.norm(z.conj().T @ z - np.eye(n), 2) > 1e-10:
        raise ValueError("Inconsistent coherent response")
    if max(abs(z.sum(axis=1) - 1)) > 1e-10:
        raise ValueError("Missing stationary reference")
    return z


def spectrum(z):
    # Group the exact model frequencies into positive/negative pairs.
    roots, basis = np.linalg.eig(z)
    angles = -np.angle(roots)
    separation = float(min(abs(a - b) for j, a in enumerate(roots) for b in roots[:j]))
    np.testing.assert_allclose(
        basis.conj().T @ basis, np.eye(len(z)), atol=1e-12, rtol=0
    )
    rows = []
    for i in np.argsort(abs(angles)):
        angle = abs(angles[i])
        if angle < 1e-10 or (rows and abs(angle - rows[-1]["frequency"]) < 1e-10):
            continue

        def projected(target):
            v = basis[:, abs(angles - target) < 1e-10]
            return v @ v.conj().T

        residue = projected(angle) - projected(-angle).conj()
        rows.append(
            dict(
                frequency=float(angle),
                signed_trace=float(np.trace(residue).real),
                endpoint=float(residue[0, 0].real),
                summed_power=float(np.linalg.norm(residue) ** 2),
            )
        )
    return rows, separation


def compare(s, at, state, calibration):
    n = len(at)
    ports = kicks(s, at, state, range(n), 1)
    z = decode(calibration, ports)
    rows, distance = spectrum(z)
    assert min(r["summed_power"] for r in rows) > 0.99
    held = kicks(s, at, state, [0], HOLD)[:, :, 0]
    predicted = 4 / n * np.linalg.matrix_power(z, HOLD)[:, 0].imag
    observed = held[0] - held[1]
    np.testing.assert_allclose(predicted, observed, atol=1e-12, rtol=0)
    return dict(
        one_sweep=ports.tolist(),
        lines=rows,
        separation=distance,
        held_endpoint_inputs=held.tolist(),
        predicted_difference=predicted.tolist(),
    )


def read(mounted=False):
    chart = extent.wiring(mounted)
    guides = {}
    for n in (6, 12):
        s, at, _, v, w = onset_scale.modes(n, chart)
        calibration = sharp(s, at)
        base = compare(s, at, v, calibration)
        other = compare(s, at, w, calibration)
        a = base["lines"][0]["frequency"]
        forecast = np.arccos(1 - np.sin(a))
        assert abs(other["lines"][0]["frequency"] - forecast) < 1e-12
        assert len(other["lines"]) == n // 2
        assert all(abs(line["signed_trace"]) < 1e-12 for line in other["lines"][:-1])
        assert abs(other["lines"][-1]["signed_trace"] + 1) < 1e-12
        assert min(base["separation"], other["separation"]) > 0.067
        guides[str(n)] = dict(
            sharp=calibration.tolist(),
            uniform=base,
            matched=other,
            matched_forecast=float(forecast),
        )
    delta = 12 * np.hypot(7, 6) * ERROR
    assert np.arcsin(delta) < 0.000111
    assert 4 * delta / (0.067 - 2 * delta) < 0.00664
    return dict(
        chart=chart,
        held_sweep=HOLD,
        guides=guides,
        error_per_probability=ERROR,
        angle_error=0.000111,
        paired_residue_error=0.00664,
    )


if __name__ == "__main__":
    extent.cli(read, __file__)
