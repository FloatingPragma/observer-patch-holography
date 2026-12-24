"""One prospective receiver comparison with a frozen settings-only selection."""

import json
import numpy as np
from scipy.stats import norm

from ...unison_loom import relativity as kg
from .. import clock_trial, trial_booking
from ..wall_balance import arrivals
from . import audit_work, drive, history, prospective, transit

ROOT = drive.HERE / "receiver"
LIMIT = norm.isf(0.005)


def frozen():
    decision = json.loads((ROOT / "selection.json").read_bytes())
    if decision["manifest"] != trial_booking.digest(ROOT / "manifest.json"):
        raise ValueError("different settlements")
    book = json.loads((ROOT / "manifest.json").read_bytes())
    designs = decision["designs"]
    key = decision["chosen"]
    if list(book) != prospective.KEYS or list(designs) != prospective.KEYS:
        raise ValueError("incomplete design")
    if key != max(book, key=lambda k: designs[k]["score"]):
        raise ValueError("changed selection")
    info, tape, _ = clock_trial.read(ROOT, key, book[key])
    return key, book[key], designs[key], info, tape


def independent(info, tape, weights):
    # Upper endpoint, incidence SVD, free propagation via the slow
    # canonical shear. Fuse the levels with coefficients on increments.
    gain, k, P, V, alpha, G, y, area, budget, z = audit_work.channels(info, tape)
    n = len(weights)
    C, sgn = kg.oriented(info)
    inst = dict(P=P, V=V, C=C, sgn=sgn)
    pred = kg.propagate(**kg.source(kg.layout(info), z, gain[:n], inst), k=k)[2::3]
    theta = np.arccos(1 - k * k / 18)
    phase = theta + np.pi * np.array([4] * 3 + [6] * 5)
    d = (1 - (k / 6) ** 2) * phase / (12 * np.sin(theta))
    a = weights[:, None] * 2 * d * pred
    diff = np.eye(n) - np.eye(n, k=-1)
    gains = gain[:n] @ P
    b = gains - G[:n] * k / 3
    s = np.sqrt(alpha * k * k / 3)
    # Least norm representation in the whitened independent raw readings.
    value = variance = 0.0
    level = np.zeros_like(a)
    for j in range(8):
        matrix = np.vstack([np.eye(n) / np.sqrt(1.5), diff / s[j]])
        coeff = np.linalg.lstsq(matrix.T, a[:, j], rcond=None)[0]
        noise = np.r_[y[:n, j] / np.sqrt(1.5), b[:, j] / s[j]]
        value += coeff @ noise
        variance += coeff @ coeff
        level[:, j] = coeff[:n] / np.sqrt(1.5)
    fraction = np.flip(np.cumsum(np.flip(weights)))
    paid = fraction[:, None] * gains
    after = np.vstack([paid[1:], np.zeros(8)])
    prices = weights @ budget[:n]
    cost = value - weights @ (pred**2 @ d)
    combined = variance + 0.24 * (area @ area)
    var = combined + np.sum((gain[:n] * fraction[:, None]) ** 2) / np.array([12, 24])
    var -= 2 * np.array([np.sum(level * after) / 4, np.sum(level * (after + paid)) / 8])
    return cost, prices, var


def run():
    key, row, design, info, tape = frozen()
    if design["score"] <= 0:
        return dict(key=key, empty=True)
    seals = arrivals.all_homes(ROOT / "records" / key, row)
    if len(seals["seals"]) != 320:
        raise ValueError("missing seal")
    result = history.read(info, tape)["ball"]
    weights = np.array(design["weights"])
    np.testing.assert_allclose(result["weights"], weights, atol=1e-8)
    expected = result["expected"] / np.sqrt(result["variance"])
    np.testing.assert_allclose(expected, design["expected"], atol=1e-8)
    cost, prices, var = independent(info, tape, weights)
    err = max(
        max(abs(var - result["variance"])), max(abs(cost - prices - result["gap"]))
    )
    if err > 1e-6:
        raise ArithmeticError("prices inconsistent")
    lower = (cost - prices - LIMIT * np.sqrt(var)).tolist()
    return dict(
        key=key,
        limit=LIMIT,
        weights=weights.tolist(),
        electric_tangent=cost,
        prices=prices.tolist(),
        gap=result["gap"],
        variance=result["variance"],
        z=result["z"],
        lower=lower,
        difference=err,
        travel=transit.check(info, transit.geometry(info)),
        arrivals=seals,
    )


if __name__ == "__main__":
    data = run()
    (ROOT / "reading.json").write_text(
        json.dumps(data, indent=1, allow_nan=False) + "\n"
    )
    print({k: v for k, v in data.items() if k not in ("arrivals", "travel")})
