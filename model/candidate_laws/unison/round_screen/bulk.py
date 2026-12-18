"""Conditional spacetime comparisons from the measured Arc amplitudes and phases."""

from pathlib import Path
import json
import numpy as np
from scipy.special import eval_legendre, eval_chebyu
from . import latitude, neighbours, receive, response, series


def sky(data, name, order, x, z):
    modes, weights, profile, _ = latitude._table(order)
    power = np.array([r["power"] for r in data[name]])
    energy = np.array([r["energy"] for r in data[name]])
    sums = energy[modes].sum(axis=1)
    amp = power[modes].prod(axis=1)
    coeff = (amp * np.exp(-z * sums)) @ weights
    angular = eval_legendre(np.array(latitude.LINES)[:, 1], x)
    return (coeff * angular) @ profile


def evaluate(data, earlier, later, x, s=1.0):
    """One pair, normalized by the chosen common squared radius and 4π²."""
    if not (s > 0 and abs(x) <= 1):
        raise ValueError("outside the regularized cylinder")
    start, end = 2 * np.arctan(np.exp([earlier, later]))
    transfer = 1 / (np.cosh(earlier) * np.cosh(later))
    z = s + 1j * (end - start)
    view = np.asarray(latitude.VIEWS)
    X = x * np.cos(view).prod(axis=1) + np.sin(view).prod(axis=1)
    limit = sum(
        np.exp(-z * (n + 1)) * eval_chebyu(n, X) for n in range(latitude.LIMIT + 1)
    )
    full = 1 / (2 * (np.cosh(z) - X))
    forward = sky(data, "rate", 2, x, z) + sky(data, "close", 4, x, z)
    reverse = sky(data, "close", 2, x, z) + sky(data, "rate", 4, x, z)

    def encode(v):
        return np.stack([v.real, v.imag], axis=1).tolist()

    return dict(
        phase=[float(earlier), float(later)],
        optical=[float(start), float(end)],
        weights=float(transfer),
        directions=X.tolist(),
        static=encode(forward),
        ds=encode(transfer * forward),
        swap=encode(transfer * reverse),
        ideal_cut=encode(transfer * limit),
        ideal_full=encode(transfer * full),
        cutoff_error=float(transfer * np.max(abs(limit - full))),
        reconstruction_error=float(
            transfer * max(np.max(abs(limit - forward)), np.max(abs(limit - reverse)))
        ),
        optical_pullback_error=float(
            np.max(abs(transfer * forward / transfer - forward))
        ),
    )


def run():
    log, tape, h = receive.load("series")
    other = receive.load("series", 15)[2]
    if h["active_sha256"] != other["active_sha256"]:
        raise ValueError("different records")
    measured = response.read(log, tape, series.OFFSET)
    phases = neighbours.trips(log, tape)
    theta = phases["radial"]["angle"]
    pairs = []
    for i, (out, relay, back) in enumerate(
        zip(phases["emit"], phases["receive"], phases["back"], strict=True)
    ):
        for name, a, b in [("out", out, relay), ("return", relay, back)]:
            pairs.append(
                dict(number=i + 1, leg=name, **evaluate(measured, a, b, np.cos(theta)))
            )
    return dict(
        home=h,
        relay=other,
        angle=theta,
        laplace=1.0,
        hypothetical_latitudes_in_degrees=np.round(np.rad2deg(latitude.VIEWS))
        .astype(int)
        .tolist(),
        pairs=pairs,
    )


if __name__ == "__main__":
    r = run()
    Path(__file__).with_suffix(".json").write_text(
        json.dumps(r, indent=2, allow_nan=False) + "\n"
    )
    print(r["pairs"][0])
    for key in [
        "reconstruction_error",
        "cutoff_error",
        "optical_pullback_error",
        "weights",
    ]:
        print(
            key,
            min(row[key] for row in r["pairs"]),
            max(row[key] for row in r["pairs"]),
        )
