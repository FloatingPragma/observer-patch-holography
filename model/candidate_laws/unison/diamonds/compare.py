"""Nested reference intervals on relayed Unison records. No oscillator or simulator state."""

import argparse
import json
from pathlib import Path

import numpy as np

from .. import observer


RESULT = Path(__file__).with_name("checks.json")


def distances(log, origin):
    """Earliest offset under previous-version references. Other dependencies are omitted."""
    near = np.asarray(log["neighbors"])
    dist = np.full(len(near), len(near), dtype=int)
    dist[origin] = 0
    for _ in range(len(near)):
        update = np.minimum(dist, 1 + dist[near].min(1))
        if np.array_equal(update, dist):
            break
        dist = update
    if dist.max() >= len(near):
        raise ValueError("unreachable origin")
    return dist


def fit_pair(r, a, b, held):
    # If A(r)=A_H tanh²(r/R), these two counts fix A_H and R.
    z = 2 * np.sqrt(a / b) - 1
    out = dict(
        r=r, counts=[a, b, held], flat_prediction=4 * b, inferred_fraction=float(z)
    )
    if 0 < z < 1:
        H = a / z
        out.update(
            radius=float(r / np.arctanh(np.sqrt(z))),
            horizon=float(H),
            ds_prediction=float(4 * b / (1 + b / H) ** 2),
            conditional_field_ratio=float((1 - np.sqrt(a / b)) / 2),
        )
    return out


def cuts(log, origin):
    d = distances(log, origin)
    radii = (2, 4, 8, 16, 32)
    A = [int(np.count_nonzero(d <= r)) for r in radii]
    interior = [int(np.count_nonzero(d < r)) for r in radii]
    volumes = [int(np.maximum(0, 2 * (r - d) + 1).sum()) for r in radii]

    def fits(c):
        return [fit_pair(r, *c[i : i + 3]) for i, r in enumerate(radii[:3])]

    return dict(
        home=origin,
        eccentricity=int(d.max()),
        radii=radii,
        closed=A,
        open=interior,
        intervals=volumes,
        count_exponents=np.log2(np.array(volumes[1:]) / volumes[:-1]).tolist(),
        closed_fits=fits(A),
        open_fits=fits(interior),
    )


def observations(hands):
    # Only use outcomes following a reset one pass earlier at the same home.
    j, i = np.nonzero((hands[1:96] != 0) & (hands[:95] != 0))
    return j + 2, i, hands[j + 1, i].astype(float)


def calculate_angle(t, i, y):
    # Middle eight increments on the first archive only.
    train = np.abs(t - 48.5) < 4
    groups = [y[train & (i % 2 == a)] for a in (0, 1)]
    x, z = [g.mean() for g in groups]
    sx, sz = [g.std(ddof=1) / np.sqrt(len(g)) for g in groups]
    return dict(
        center_angle=float(np.arctan2(-z, x)),
        conditional_se=float(np.hypot(z * sx, x * sz) / (x * x + z * z)),
        readings=[len(g) for g in groups],
    )


def increment(t, center, r, R):
    """Dimensionless interval modular displacement times 2π on a central worldline."""

    def distance(x):
        return x if R is None else np.sinh(x / (2 * R))

    def cross(x):
        return np.log(distance(x - center + r) / distance(center + r - x))

    return cross(t) - cross(t - 1)


def compare(observed, calibration, angle, R):
    t, home, y = observed
    select = (np.abs(t - 48.5) > 14) & (np.abs(t - 48.5) < 20)
    t, home, y = t[select], home[select], y[select]
    axis = (home % 2) * np.pi / 2

    def error(pred):
        return ((np.cos(pred + axis) - y) / 2) ** 2

    def summary(values):
        # Sampling errors grouped by active source, conditional on the training fit.
        units, ix = np.unique(home, return_inverse=True)
        averages = np.bincount(ix, weights=values - values.mean())
        return dict(
            mean=float(values.mean()),
            home_se=float(
                np.linalg.norm(averages)
                / len(values)
                * np.sqrt(len(units) / (len(units) - 1))
            ),
        )

    baseline = error(angle)
    output = dict(
        step_brier=summary(baseline), outcomes=len(t), origins=len(np.unique(home))
    )
    for name, center, r in (("outer", 48, 48), ("inner", 48, 24), ("shifted", 50, 24)):
        losses = []
        null_averages = []
        for radius in (None, R):
            norm = increment(calibration, center, r, radius).mean()
            pred = angle * increment(t, center, r, radius) / norm
            losses.append(error(pred))
            # Uniform step null at the calibration angle. Its expected Brier
            # excess is exactly the squared change in the forecast probability.
            null_averages.append(
                float(np.mean(((np.cos(pred + axis) - np.cos(angle + axis)) / 2) ** 2))
            )
        output[name] = dict(
            flat_minus_step=summary(losses[0] - baseline),
            ds_minus_step=summary(losses[1] - baseline),
            ds_minus_flat=summary(losses[1] - losses[0]),
            expected_ds_minus_flat_if_uniform=null_averages[1] - null_averages[0],
        )
    return output


def controls(R):
    # Independently evaluate the interval log ratio before and after an exponential
    # change of optical time, then compare the two finite-step implementations.
    t = np.arange(28.0, 69.0)
    y = np.exp((t - 48) / R)
    lo, hi = np.exp(-24 / R), np.exp(24 / R)
    alternative = np.diff(np.log((y - lo) / (hi - y)))
    np.testing.assert_allclose(alternative, increment(t[1:], 48, 24, R), atol=1e-13)
    r = 8
    simulated = [3000 * np.tanh(j * r / R) ** 2 for j in (1, 2, 4)]
    fit = fit_pair(r, *simulated)
    np.testing.assert_allclose(fit["ds_prediction"], simulated[-1], atol=1e-10)
    np.testing.assert_allclose(fit["radius"], R, atol=1e-10)
    # Breadth expansion on the planar trivalent honeycomb, without curvature.
    cells = {(0, 0, 0)}
    planar = []
    for j in range(1, 9):
        cells |= {
            (a + (2 * c - 1) * u, b + (2 * c - 1) * v, 1 - c)
            for a, b, c in cells
            for u, v in ((0, 0), (1, 0), (0, 1))
        }
        if j in (2, 4, 8):
            planar.append(len(cells))
        if len(cells) != 1 + 3 * j * (j + 1) // 2:
            raise ValueError("honeycomb count")
    # A second conditional comparison independent of the area recovery.
    ratio = (np.sinh(2 * r / (2 * R)) / np.sinh(4 * r / (2 * R))) ** 2
    np.testing.assert_allclose(fit["conditional_field_ratio"], ratio, atol=1e-13)
    return dict(
        synthetic_ds_fit=fit,
        honeycomb=fit_pair(2, *planar),
        modular_increment_max_error=float(
            np.max(abs(alternative - increment(t[1:], 48, 24, R)))
        ),
    )


def audit():
    receipts = {}
    observations_by_seed = {}
    comparison = None
    for folder, seed in ((3, "1804"), ("repeat", "2804"), ("prospective", "3804")):
        log, _, hands, receipt = observer.receive(folder, who=0)
        if log["passes"] < 96:
            raise ValueError("incomplete active interval")
        intervals = [cuts(log, i) for i in (0, len(log["faces"]) - 1)]
        if comparison is None:
            comparison = intervals
        elif comparison != intervals:
            raise ValueError("different reference geometry")
        receipts[seed] = receipt
        observations_by_seed[seed] = observations(hands)
    R = comparison[0]["closed_fits"][2]["radius"]
    first = observations_by_seed["1804"]
    calibration = first[0][np.abs(first[0] - 48.5) < 4]
    training = calculate_angle(*first)
    scores = {
        name: compare(data, calibration, training["center_angle"], R)
        for name, data in observations_by_seed.items()
    }
    pooled = tuple(
        np.concatenate([panel[i] for panel in observations_by_seed.values()])
        for i in range(3)
    )
    return dict(
        receipts=receipts,
        reference_intervals=comparison,
        assumed_radius=R,
        controls=controls(R),
        training=training,
        signs_by_seed=scores,
        pooled=compare(pooled, calibration, training["center_angle"], R),
        angle_sensitivity=[
            compare(
                pooled,
                calibration,
                training["center_angle"] + j * training["conditional_se"],
                R,
            )
            for j in (-1, 1)
        ],
    )


def verify(saved, measured):
    if isinstance(measured, dict):
        if saved.keys() != measured.keys():
            raise ValueError("keys differ")
        for k, v in measured.items():
            verify(saved[k], v)
    elif isinstance(measured, (list, tuple)):
        for a, b in zip(saved, measured, strict=True):
            verify(a, b)
    elif isinstance(measured, float):
        np.testing.assert_allclose(saved, measured, rtol=1e-10, atol=1e-12)
    elif saved != measured:
        raise ValueError("different receipt")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    data = audit()
    if parser.parse_args().write:
        RESULT.write_text(json.dumps(data, allow_nan=False, indent=2) + "\n")
    else:
        verify(json.loads(RESULT.read_text()), data)
    print(data["training"], data["pooled"])
