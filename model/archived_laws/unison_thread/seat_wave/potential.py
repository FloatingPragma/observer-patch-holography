"""Test action and response on measured circulation changes at the same rings."""

import json
import numpy as np

from . import pulse_data
from .impulse import delta, largest, TOL


def response(x):
    return np.expm1(1j * x[..., None] * np.array([1 / 9, -1 / 6]))


def k(z):
    return z.real @ np.array([2 / 15, 3 / 10])


def slope(z):
    # Derivative of six times the potential, before degree weighting.
    return z.imag @ np.array([2 / 15, -1 / 5])


def one(settings, w, opening, rates, c):
    d = delta(w // 3 % 3 - w // 27)
    curl = d @ c.T
    weight = 6 / abs(c).sum(1)
    z = delta(rates[:, :, ::2] + 1j * rates[:, :, 1::2])
    one = np.array([len(t) == 1 for t in settings])
    double = np.array([len(t) == 2 for t in settings])
    known = np.zeros(len(c), bool)
    amp = np.zeros((len(c), 2), complex)
    calibrated = np.zeros(curl.shape, bool)
    bounds = []
    for j in np.flatnonzero(np.any(curl, axis=0)):
        training = np.flatnonzero(one & (curl[:, j] != 0))
        if not len(training):
            continue
        first = training[0]
        calibrated[first, j] = True
        amp[j] = z[first, j] / response(curl[first, j])
        if np.any(abs(amp[j]) > np.array([3, 2]) + TOL):
            raise ValueError("trace dimensions")
        known[j] = True
        grid, step = np.linspace(curl[:, j].min(), curl[:, j].max(), 257, retstep=True)
        values = k((1 + response(grid)) * amp[j])
        margin = step * 13 / 180 + TOL
        bounds.append(
            dict(
                ring=int(j),
                first=list(settings[first]),
                minimum=float(grid[0]),
                maximum=float(grid[-1]),
                lower=float(min(values) - margin),
                upper=float(max(values) + margin),
                positive=bool(min(values) > margin),
                negative=bool(max(values) < -margin),
                sign_change=bool(min(values) < -TOL and max(values) > TOL),
            )
        )
    covered = ~np.any(curl[:, ~known] != 0, axis=1)
    used = covered & double
    pred = response(curl) * amp[None, :, :]

    # V is the action potential. Its gradient gives the negative kick divided by six.
    def energy(r):
        return -(r.real.sum(2) @ weight) / 5

    def gradient(r):
        return (slope(r) * weight) @ c

    expected = energy(pred)
    real = energy(z)
    gx = gradient(z)
    quadratic = (
        curl @ slope(amp * weight[:, None]) + (curl**2) @ (weight * k(amp)) / 18
    ) / 6
    linear = (curl * (weight * k(amp) / 9)) @ c
    work = np.sum(gx * d, axis=1)
    # Every fitted ring contributes one calibration. Predictions exclude those entries.
    unseen = (curl != 0) & known[None, :] & ~calibrated
    de = (expected - real)[used]
    response_error = (gradient(pred) - gx)[used]
    signed = real[used]
    if largest(de) > TOL or largest(response_error) > TOL:
        raise ValueError("unexpected discrepancy")
    # Follow-up questions. Compare each pair only once in archive order.
    i, j = np.triu_indices(len(signed), 1)
    variation = signed[j] - signed[i]
    pair_error = de[j] - de[i]
    isolated = []
    for idx in np.flatnonzero(one & (np.sum(d * d, axis=1) == 1)):
        (edge,) = settings[idx]
        if (
            abs(d[idx, edge]) != 1
            or w[0, edge] // 9 != w[idx, edge] // 9
            or not covered[idx]
        ):
            raise ValueError("different incoming comparison")
        x = curl[idx]
        direct = (
            weight
            @ (z[idx, :, 0].imag * np.tan(x / 36) - z[idx, :, 1].imag * np.tan(x / 24))
        ) / 10
        midpoint = energy(response(curl[idx : idx + 1] / 2) * amp[None, :, :])[0]
        inferred = real[idx] / 2 - midpoint
        if abs(direct - inferred) > TOL:
            raise ValueError("midpoint")
        isolated.append(
            dict(
                edge=edge,
                gain=int(d[idx, edge]),
                incoming=int(w[0, edge] // 9),
                measured_difference=float(real[idx]),
                excess=float(direct),
                reference_error=float(abs(direct - inferred)),
                total=float(1 / 48 + direct),
            )
        )
    return dict(
        pairs=dict(
            count=len(i),
            positive=int(sum(variation > TOL)),
            negative=int(sum(variation < -TOL)),
            error=largest(pair_error),
        ),
        isolated=isolated,
        covered=int(sum(covered) - 1),
        missing=int(sum(~covered)),
        both=int(sum(used)),
        predictions=int(unseen.sum()),
        positive=int(sum(signed > TOL)),
        negative=int(sum(signed < -TOL)),
        work_error=largest((np.sum(gradient(pred) * d, axis=1) - work)[used]),
        magnitude=largest(signed),
        force=largest(gx[used]),
        energy_error=largest(de),
        force_error=largest(response_error),
        quadratic_error=largest((quadratic - real)[used]),
        linear_force_error=largest((linear - gx)[used]),
        unseen_error=largest((pred - z)[unseen]),
        rings=bounds,
    )


def report():
    return {str(m): one(*args) for m, *args in pulse_data.read()}


if __name__ == "__main__":
    print(json.dumps(report(), indent=2, allow_nan=False))
