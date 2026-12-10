"""Infer one-quantum occupation from clipped electric readings on the three-face receiver."""

import argparse
from hashlib import sha256
from itertools import combinations
import json
from math import factorial
from pathlib import Path

import numpy as np
from scipy.special import erfc
from scipy.stats import beta

from ....observer_tests.photon.charge_loop_quantum import measure as sender


HERE = Path(__file__).resolve().parent
PAIRS = list(combinations(range(3), 2))
POWERS = [(i,) for i in range(3)] + [(i, i) for i in range(3)] + PAIRS
SEED = 2026121109
LIMIT = 10.0
EXP_MOMENT_BOUND = 64
TAIL = 0.01 / (4 * len(POWERS))
INCOMING = 2**36
DIRECT = 2**31


def clock_weights(frequencies):
    # A positive three-appointment polynomial with zeros at exp(±i angle).
    angles = [n * w for w in frequencies for n in (2, 4)]
    for i, j in PAIRS:
        angles += [2 * (frequencies[i] + sign * frequencies[j]) for sign in (1, -1)]
    weights = np.ones(1)
    factors = []
    for angle in angles:
        wait = next(t for t in range(1, 100) if np.cos(t * angle) < -0.1)
        middle = -2 * np.cos(wait * angle)
        factor = np.zeros(2 * wait + 1)
        factor[[0, wait, 2 * wait]] = [1, middle, 1]
        weights = np.convolve(weights, factor / (2 + middle))
        factors.append(wait)
    times = np.arange(len(weights))
    np.testing.assert_allclose(
        np.exp(1j * np.outer(angles, times)) @ weights, 0, atol=2e-14
    )
    assert min(weights) >= 0 and abs(weights.sum() - 1) < 2e-14
    return weights, factors


def clipped_moments(center, nodes):
    # Distribution exp(-(x-z)^2)/sqrt(pi); imaginary z gives the interference term.
    if nodes is None:
        outside = (erfc(LIMIT - center) + erfc(LIMIT + center)) / 2
        pos = np.exp(-((LIMIT - center) ** 2)) / (2 * np.sqrt(np.pi))
        neg = np.exp(-((-LIMIT - center) ** 2)) / (2 * np.sqrt(np.pi))
        # Integration by parts of x^k times the Gaussian inside the two thresholds.
        moments = [1 - outside, center * (1 - outside) + neg - pos]
        for k in range(2, 5):
            boundary = (-LIMIT) ** (k - 1) * neg - LIMIT ** (k - 1) * pos
            moments.append(center * moments[-1] + (k - 1) * moments[-2] / 2 + boundary)
        return [moments[k] + outside * LIMIT**k for k in (2, 4)]
    x, weights = np.polynomial.legendre.leggauss(nodes)
    x, weights = LIMIT * x, LIMIT * weights
    density = np.exp(-((x - center[..., None]) ** 2)) / np.sqrt(np.pi)
    outside = (erfc(LIMIT - center) + erfc(LIMIT + center)) / 2
    return [density @ (weights * x**k) + outside * LIMIT**k for k in (2, 4)]


def click_rates(d, phase, weights, arm, efficiency, nodes):
    strength = np.vdot(d, d).real
    overlap = np.exp(-2 * strength)
    z = np.sqrt(efficiency) * d[:, None] * phase[:, None] ** np.arange(len(weights))
    if arm == "matched_coherent":
        z /= np.sqrt(np.tanh(strength))
    if arm == "vacuum":
        z *= 0
    x = np.sqrt(2) * z
    ordinary = clipped_moments(x.real, nodes)
    cross = clipped_moments(1j * x.imag, nodes)
    rates = []
    for indices in POWERS:

        def moment(m):
            if len(indices) == 1:
                return m[0][indices[0]]
            i, j = indices
            return m[1][i] if i == j else m[0][i] * m[0][j]

        gross = moment(ordinary)
        if arm == "odd":
            gross = (gross - overlap * moment(cross).real) / (1 - overlap)
        full_scale = LIMIT ** (2 * len(indices))
        probability = gross @ weights / full_scale
        assert 0 < probability < 1
        rates.append(float(probability))
    # Gaussian envelope for the independent clipping bound in the stated source family.
    # A normalized two-branch cat is dominated pointwise by 2/(1-overlap) times its marked mixture.
    envelope = (1 - 0.25) ** -0.5 * np.exp(np.max(x.real**2) / 3)
    assert envelope * (2 / (1 - overlap) if arm == "odd" else 1) < EXP_MOMENT_BOUND
    return rates


def outward(interval):
    lo, hi = interval
    return [int(np.floor(lo * 1e6)), int(np.ceil(hi * 1e6))]


def infer(banks):
    bounds = []
    for record, indices in zip(banks, POWERS, strict=True):
        clicks, n = record["yes"], record["accepted"]
        norm = LIMIT ** (2 * len(indices))
        # Clopper-Pearson on the marginal randomized-appointment Bernoulli outcome.
        lo = beta.ppf(TAIL / 2, clicks, n - clicks + 1)
        hi = beta.isf(TAIL / 2, clicks + 1, n - clicks)
        tail = EXP_MOMENT_BOUND * norm * np.exp(-(LIMIT**2) / 4)
        if len(indices) == 2 and indices[0] != indices[1]:
            tail *= 2
        bounds.append([norm * lo - 1e-8, norm * hi + tail + 1e-8])

    def combine(coeffs, constant):
        lo, hi = constant, constant
        for c, b in zip(coeffs, bounds, strict=True):
            lo += c * b[int(c < 0)]
            hi += c * b[int(c >= 0)]
        return np.array([lo, hi])

    n_coeff = np.array([1] * 3 + [0] * 6)
    f_coeff = np.array([-4] * 3 + [2 / 3] * 3 + [2] * 3)
    mean = combine(n_coeff, -1.5)
    factorial = combine(f_coeff, 3)
    single_lower = combine(n_coeff - f_coeff, -4.5)[0]
    return dict(
        mean_quanta_millionths=outward(mean),
        factorial_second_millionths=outward(factorial),
        single_probability_lower_millionths=int(np.floor(max(0, single_lower) * 1e6)),
        two_or_more_probability_upper_millionths=int(
            np.ceil(min(1, max(0, factorial[1]) / 2) * 1e6)
        ),
    )


def acquire():
    room, wiring, (forward, backward, _), _ = sender.setup()
    d = (
        room.history(sender.spaced(forward, 7))
        - room.history(sender.spaced(backward, 7))
    ) / 2
    strength = np.vdot(d, d).real
    herald = -np.expm1(-2 * strength) / 2
    weights, factors = clock_weights(-np.angle(room.phase))
    meter = (
        np.diag(np.sqrt(room.nu / sender.KAPPA))
        @ room.V.T
        @ np.linalg.solve(room.K, room.C.T)
    )
    # Endpoint orientation, longitudinal gradients and arbitrary face-coordinate changes.
    _, _, _, incidence, _ = sender.geometry(wiring)
    np.testing.assert_allclose(meter @ np.asarray(incidence, float).T, 0, atol=1e-14)
    for a in np.eye(3):
        np.testing.assert_allclose(
            meter @ room.C @ a,
            np.sqrt(2) * room.coords(a, np.zeros(3)).real,
            atol=1e-14,
        )
    rng = np.random.default_rng(SEED)
    arms = []
    for arm, eta in (
        ("odd", 1.0),
        ("matched_coherent", 1.0),
        ("vacuum", 1.0),
        ("odd", 0.5),
    ):
        rates = click_rates(d, room.phase, weights, arm, eta, None)
        check = click_rates(d, room.phase, weights, arm, eta, 160)
        np.testing.assert_allclose(rates, check, atol=1e-14, rtol=1e-13)
        # Preserve a portable binary response sampler; max added point-error <5.1e-11
        # even on the full-scale fourth-power meter. Stored integer probabilities
        # are not used to infer the moments.
        rates = np.rint(np.asarray(rates) * 1e14).astype(np.int64)
        banks = []
        for indices, rate in zip(POWERS, rates, strict=True):
            n = int(rng.binomial(INCOMING, herald)) if arm == "odd" else DIRECT
            banks.append(
                dict(
                    indices=list(indices),
                    launches=INCOMING if arm == "odd" else n,
                    accepted=n,
                    yes=int(rng.binomial(n, int(rate) / 1e14)),
                )
            )
        result = infer(banks)
        # Independent number-basis calculation after attenuation. N'|N is binomial(N,eta).
        p = [1.0] if arm == "vacuum" else []
        if not p:
            if arm == "odd":
                p = [
                    strength**j / factorial(j) / np.sinh(strength) if j % 2 else 0.0
                    for j in range(24)
                ]
            else:
                mu = strength / np.tanh(strength)
                p = [np.exp(-mu) * mu**j / factorial(j) for j in range(24)]
        assert abs(sum(p) - 1) < 1e-14
        n = np.arange(len(p))
        predictions = [eta * np.dot(n, p), eta**2 * np.dot(n * (n - 1), p)]
        p_one = sum(p[j] * j * eta * (1 - eta) ** (j - 1) for j in range(1, len(p)))
        for value, key in zip(
            predictions, ("mean_quanta_millionths", "factorial_second_millionths")
        ):
            lo, hi = result[key]
            assert lo <= value * 1e6 <= hi
        assert p_one * 1e6 >= result["single_probability_lower_millionths"]
        arms.append(
            dict(source=arm, receiver_efficiency=eta, records=banks, inferred=result)
        )
    base, control, blank, held = (a["inferred"] for a in arms)
    assert base["single_probability_lower_millionths"] > 800_000
    assert control["factorial_second_millionths"][0] > 800_000
    assert base["factorial_second_millionths"][1] < 100_000
    assert blank["mean_quanta_millionths"][0] < 0 < blank["mean_quanta_millionths"][1]
    forecast = [
        int(np.floor(base["mean_quanta_millionths"][0] / 2)),
        int(np.ceil(base["mean_quanta_millionths"][1] / 2)),
    ]
    assert max(forecast[0], held["mean_quanta_millionths"][0]) <= min(
        forecast[1], held["mean_quanta_millionths"][1]
    )
    return dict(
        release="20261203-electric-seams-v1",
        level=202,
        manifest_sha256=wiring["manifestSHA256"],
        wiring_sha256=sha256(sender.WIRING.read_bytes()).hexdigest(),
        sender=sender.SOURCE,
        diagnostic_station=sender.METER,
        random_seed=SEED,
        appointment_factor_waits=factors,
        last_comparison=len(weights) - 1,
        arms=arms,
        half_efficiency_held_mean_forecast_millionths=forecast,
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    opts = parser.parse_args()
    result = acquire()
    path = HERE / "readings.json"
    if opts.write:
        path.write_text(json.dumps(result, indent=2) + "\n")
    elif result != json.loads(path.read_text()):
        raise SystemExit("Electric occupation counter receipt differs")
    for arm in result["arms"]:
        print(arm["source"], arm["receiver_efficiency"], arm["inferred"])
