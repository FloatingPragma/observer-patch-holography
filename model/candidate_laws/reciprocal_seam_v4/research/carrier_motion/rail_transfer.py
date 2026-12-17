"""Infer a coherent eleven-home return and its modular clock from five surface modes."""

import json
from itertools import combinations
from math import asin, log, pi, sqrt

import numpy as np

from .rail_motion import read
from .registration import HERE, digest

D = 11
SITES = "GABCDEHJKLF"
# Allow for sign rounding and numerical arithmetic in the supplied calibration.
EPS = 2e-11
GUARD = 1e-12


def matrix(x):
    return np.stack((x.real, x.imag), axis=-1).tolist()


def unpack(x):
    a = np.asarray(x)
    return a[..., 0] + 1j * a[..., 1]


def unitary(V):
    L, _, R = np.linalg.svd(V)
    return L @ R


def instrument(row, unit):
    calibration = np.array(row["calibration"]) / unit
    inv = np.linalg.inv(calibration)
    err = 2 * EPS * abs(inv).sum(axis=0) + GUARD
    singular = float(np.linalg.svd(calibration, compute_uv=False)[-1] - D * EPS)
    if singular <= 0:
        raise ValueError("The calibrated modes have no stable left inverse")

    def read_(key):
        return (np.array(row[key]) / unit) @ inv

    def read_pair(key):
        y = read_(key)
        return y[..., 0, :] + 1j * y[..., 1, :]

    return (
        calibration,
        err,
        singular,
        read_("unmarked"),
        read_pair("single_reversal"),
        read_pair("triple_reversal"),
    )


def split(p, flips, e, sites):
    a, b = p[:2]
    if np.min(p - e) <= 0:
        raise ValueError("The three triggered distributions must have full support")
    # Column zero needs no intervention. The sum over the columns is b.
    if sorted(sites) != list(range(1, D)):
        raise ValueError("The first challenges must cover all but G")
    K = np.empty((D, D), dtype=complex)
    K[:, sites] = (b - flips).T / 2
    K[:, 0] = b - K[:, 1:].sum(axis=1)
    ke = np.tile(((1 + sqrt(2)) / 2 * e)[:, None], (1, D))
    ke[:, 0] = e + ke[:, 1:].sum(axis=1)
    d = np.sqrt(np.outer(b, a))
    de = max_outer(a, b, e, d)
    V = K / d
    # The exact matrix elements have modulus at most one.
    ve = (ke + de) / d + GUARD
    v = unitary(V)
    bound = 2 * np.linalg.norm(ve) + GUARD
    if np.linalg.norm(V - v, ord=2) > bound:
        raise ValueError("The first transfer is incompatible with unitarity")
    return v, float(bound)


def max_outer(a, b, e, d):
    return np.maximum(
        d - np.sqrt(np.outer(b - e, a - e)), np.sqrt(np.outer(b + e, a + e)) - d
    )


def close(v, ve, p, k, e, sign):
    weights = 1 / np.sqrt(p)
    # Remove the unknown phases at the last stop by row-wise cross multiplication.
    A = weights[:, None] * (p[:, None] * v * sign - k[:, None] * v)
    Ae = max(weights * (p + abs(k))) * ve + (1 + sqrt(2)) * max(weights * e) + GUARD
    _, s, R = np.linalg.svd(A)
    if s[-1] > Ae or s[-2] <= Ae:
        raise ValueError("No isolated phase calibration")
    z = R[-1].conj()
    dz = sqrt(2) * Ae / s[-2] + GUARD
    if min(abs(z)) <= dz:
        raise ValueError("Unresolved site phase")
    x = z / abs(z)
    u = x[:, None] * v
    # Fix the immaterial SVD phase by one visible diagonal element.
    if abs(u[0, 0]) < 0.1:
        raise ValueError("A different phase convention is needed")
    u = u * (u[0, 0].conjugate() / abs(u[0, 0]))
    # The distance is minimized over a common scalar phase.
    err = ve + 2 * dz / min(abs(z)) + GUARD
    return (
        u,
        float(err),
        {
            "least_resolved_singular": float(s[-2] - Ae),
            "null_residual": float(s[-1]),
            "matrix_error": float(Ae),
            "phase_vector_error": float(dz),
        },
    )


def observable_span(U, error):
    # Two families of projectors generate a matrix unit for every
    # pair of columns with a common visible row. Test connectivity.
    witness = []
    reached = {0}
    while len(reached) < D:
        left = [
            (min(abs(U[y, x]), abs(U[y, z])), x, y, z)
            for x in sorted(reached)
            for y in range(D)
            for z in range(D)
            if z not in reached
        ]
        val, x, y, z = max(left, key=lambda a: (round(float(a[0]), 6), *a[1:]))
        if val <= error:
            raise ValueError(
                "The two surfaces do not certify a connected set of matrix units"
            )
        witness.append([x, y, z])
        reached.add(z)
    return {
        "common_rows": witness,
        "minimum_amplitude": float(
            min(min(abs(U[y, x]), abs(U[y, z])) for x, y, z in witness) - error
        ),
    }


def decode(raw, name):
    row = raw["panels"][name]
    C, e, s, p, X, Y = instrument(row, raw["unit"])
    v, ve = split(p, X, e, raw["first_sites"])
    sign = np.ones(D)
    sign[raw["second_sites"]] = -1
    U, error, condition = close(v, ve, p[2], Y, e, sign)
    return (
        C,
        U,
        {
            "singular_floor": s,
            "max_component_error": float(e.max()),
            "first_return_error": ve,
            "phase_calibration": condition,
            "operator_error": error,
            "operator": matrix(U),
            "algebra": observable_span(U, error),
        },
    )


def clock(U, error):
    z, v = np.linalg.eig(U)
    w = abs(v[0]) ** 2
    order = np.argsort(-w)
    w, z = w[order], z[order]
    sep = float(np.min(abs(z[:, None] - z[None, :]) + np.eye(D) * 3))
    if sep <= 2 * error:
        raise ValueError("The reference spectrum is unresolved")
    # The true unitary has one eigenvalue per disjoint estimated disk.
    # Project the true eigenvector outside the associated estimated line.
    we = error / (sep - error) + GUARD
    theta = 4 * asin(error / 2) + GUARD
    if min(w) <= we or min(-np.diff(w)) <= 2 * we:
        raise ValueError("Ambiguous ordering of the measured weights")
    pairs = []
    for i, j in combinations(range(D), 2):
        angle = float(np.angle(z[j] / z[i]))
        if min(abs(angle), abs(angle - pi / 10)) <= theta:
            raise ValueError("Could not decide the signed branch")
        if 0 < angle < pi / 10:
            pairs.append((i, j))
    i, j = max(pairs, key=lambda ij: w[ij[0]] * w[ij[1]])
    assert all(
        (w[i] - we) * (w[j] - we) > (w[a] + we) * (w[b] + we)
        for a, b in pairs
        if (a, b) != (i, j)
    )
    gap = [log((w[i] - we) / (w[j] + we)), log((w[i] + we) / (w[j] - we))]
    angle = float(np.angle(z[j] / z[i]))
    return {
        "separation": sep,
        "weights": w.tolist(),
        "weight_error": we,
        "candidates": [[a + 1, b + 1] for a, b in pairs],
        "chosen": [i + 1, j + 1],
        "angular_step": [angle - theta, angle + theta],
        "gap": gap,
        "step": [(angle - theta) / gap[1], (angle + theta) / gap[0]],
    }


def predict(U, n, origin=0):
    return np.linalg.matrix_power(U, n)[:, origin]


def phase_test(U, C, row, unit, error):
    # At J after three free returns mark the second colour by +i.
    # An independent observer can reverse just this challenge.
    Y = np.array(row["withheld"]) / unit
    reader = Y[0] + 1j * Y[1]

    def signs(sign):
        psi = predict(U, 3)
        psi[7] *= sign
        alt = np.linalg.matrix_power(U, 4) @ psi
        return (predict(U, 7).conj() * alt) @ C

    # Two legs of length seven plus two rounded arrays.
    allowance = 14 * error + 4 * EPS
    dev = float(max(abs(reader - signs(1j))))
    reverse = float(max(abs(reader - signs(-1j))))
    if dev >= allowance or reverse <= allowance:
        raise ValueError("The held phase was not resolved")
    return {"error": dev, "allowance": allowance, "reversed": reverse}


def marked(U, error, count, source):
    start = source["guide"][0]
    record = next(
        r
        for r in source["trials"]
        if r["marked"] and r["tag"] == "1" and r["launch"] == start
    )
    n = source["shots"]
    # Data are the independent tag-1 monitored sample. All paths over
    # eleven sites enter the allowance, including zero-count words.
    allowed = sqrt(log(2 * D**3 / 0.0005) / (2 * n)) + 6 * error
    freq = {k: x / n for k, x in count.items()}
    law = abs(U) ** 2
    truth = law[:, 0, None, None] * law.T[:, :, None] * law.T[None, :, :]
    obs = np.zeros_like(truth)
    for word, y in freq.items():
        assert word[0] == "G"
        obs[tuple(SITES.index(x) for x in word[1:])] = y
    assert sum(a + b for *_, a, b in record["rows"]) == n
    assert np.isclose(obs.sum(), 1)
    dev = float(abs(obs - truth).max())
    assert dev < allowed
    return {
        "observed_words": len(freq),
        "max_error": dev,
        "allowance": allowed,
        "GBAJ": [float(truth[2, 1, 7]), freq["GBAJ"]],
    }


def temporal(U, error):
    # Project at one home and turn the colour into an orthogonal reference.
    # The launch amplitudes at the four marks cancel from both tests.
    dates = (3, 5, 7, 9)
    least = min(float(min(abs(predict(U, s)))) - s * error for s in dates)
    if least <= 0:
        raise ValueError("Cannot cancel an unknown zero gain")
    a, b, c = [np.diag(np.linalg.matrix_power(U, n)) for n in (2, 4, 6)]
    if min(min(abs(a)), min(abs(b)), min(abs(c))) <= 6 * error:
        raise ValueError("An optical weight is unresolved")
    data = {}
    for i, site in enumerate(SITES):
        x, y, z = abs(a[i]), abs(b[i]), abs(c[i])
        A = [(x - 2 * error) / (y + 4 * error), (x + 2 * error) / (y - 4 * error)]
        B = [
            1 + sqrt((x - 2 * error) / (z + 6 * error)),
            1 + sqrt((x + 2 * error) / (z - 6 * error)),
        ]
        miss = max(A[0] - B[1], B[0] - A[1])
        assert miss > 0
        angle = abs(np.angle(-(a[i] ** 2) / b[i]))
        # A weight-one timelike current has a negative real cycle.
        angular = angle - 2 * asin(2 * error / x) - asin(4 * error / y)
        assert angular > 0
        data[site] = {
            "D": [float(v) for v in A],
            "required": [float(v) for v in B],
            "gap": float(miss),
            "angle_lower": float(angular),
        }
    return {
        "visits": list(dates),
        "minimum_arrival_amplitude": least,
        "sites": data,
        "minimum_magnitude_gap": min(v["gap"] for v in data.values()),
        "minimum_phase_gap": min(v["angle_lower"] for v in data.values()),
    }


def audit(U, error, name, osc, controls):
    # None of these terminals or calibration records enter decode() or clock().
    original = controls["rail_motion"]
    source = controls["rail_lags"]
    ref = controls["rail_clock"]["panels"][name]
    saved = original["panels"][name]
    p = np.array(saved["probabilities"])
    test = np.array([abs(predict(U, n)) ** 2 for n in range(11)])
    assert np.all(abs(test - p) <= saved["eps"] + 2 * error * np.arange(11)[:, None])
    weights = np.array(ref["weight_intervals"])
    for value, (a, b) in zip(osc["weights"], weights, strict=True):
        assert value + osc["weight_error"] >= a and value - osc["weight_error"] <= b
    assert osc["candidates"] == ref["positive_half_turn_pairs"]
    step = osc["step"]
    assert all(
        n * step[1] >= a and n * step[0] <= b for n, (a, b) in enumerate(ref["times"])
    )
    # Predict terminal G probabilities at each of the 1,034 unique lags.
    # Use the whole rectangular count record for comparison.
    obs = np.array(source["panels"][name]) / source["shots"]
    duration = np.add.outer(*[np.arange(k) for k in obs.shape])
    launch = np.eye(D)[:, 0]
    report = []
    for _ in range(int(duration.max()) + 1):
        report.append(abs(launch[0]) ** 2)
        launch = U @ launch
    deviation = abs(np.array(report)[duration] - obs)
    delta = sqrt(log(4 * obs.size / 0.0005) / (2 * source["shots"]))
    assert np.all(deviation <= delta + 2 * duration * error)
    return {
        "max_material_difference": float(abs(test - p).max()),
        "held_counts": int(obs.size),
        "unique_lags": len(report),
        "max_lag_difference": float(deviation.max()),
        "sampling_radius": delta,
        "worst_propagated_allowance": float(delta + 2 * duration.max() * error),
        "choice_checked": osc["candidates"],
        "G_times": len(ref["times"]),
    }


def make():
    raw = read("rail_interference")
    work = {}
    for h in raw["panels"]:
        C, U, d = decode(raw, h)
        error = d["operator_error"]
        d["clock"] = clock(U, error)
        d["phase_test"] = phase_test(U, C, raw["panels"][h], raw["unit"], error)
        d["local_current"] = temporal(U, error)
        work[h] = d
    # Unseal records for the separate direct checks.
    names = ["rail_clock", "rail_motion", "rail_tags", "rail_history", "rail_lags"]
    ref = {n: read(n) for n in names}
    assert (
        raw["signals_sha256"]
        == ref["rail_lags"]["signals_sha256"]
        == ref["rail_tags"]["signals_sha256"]
    )
    assert raw["guide"] == ref["rail_motion"]["guide"] == ref["rail_tags"]["guide"]
    assert ref["rail_history"]["inputs"]["rail_tags.json"] == digest(
        HERE / "rail_tags.json"
    )
    assert ref["rail_motion"]["inputs"]["rail_signals.json"] == raw["signals_sha256"]
    assert ref["rail_clock"]["inputs"]["rail_lags.json"] == digest(
        HERE / "rail_lags.json"
    )
    for h, d in work.items():
        U = unpack(d["operator"])
        error = d["operator_error"]
        d["terminal"] = audit(U, error, h[0], d["clock"], ref)
        d["tracks"] = marked(
            U, error, ref["rail_history"]["audit"]["counts"], ref["rail_tags"]
        )
    # Blank arrival phases at stop seven align the two site frames.
    # Compare up to one common phase. No optimization over site phases.
    A = unpack(work["P"]["operator"])
    disagreements = {}
    for name in ["Q", "Q_classes"]:
        B = unpack(work[name]["operator"])
        phase = np.vdot(B, A) / abs(np.vdot(B, A))
        rms = float(np.linalg.norm(A - phase * B) / sqrt(D))
        assert rms <= work["P"]["operator_error"] + work[name]["operator_error"]
        disagreements[name] = rms
    return {
        "scope": "2a and 2b. Computed sign expectations. Calibrated surface modes, identical colour transport and stationary unitary on the one-positive G release. No optical time assigned.",
        "source": {
            k: raw[k] for k in ("release", "run", "manifest_sha256", "seed", "guide")
        },
        "inputs": {
            f"{k}.json": digest(HERE / f"{k}.json")
            for k in [*names, "rail_interference"]
        },
        "expectation_error": EPS,
        "new_sampling_risk": 0.001,
        "aligned_rms": disagreements,
        "panels": work,
    }


if __name__ == "__main__":
    print(json.dumps(make(), indent=1))
