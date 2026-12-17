"""Four yes/no readings at one site predict five later position laws.

The sampler and independent comparison use the physical instrument. The
predictor sees only local word counts and prior calibrations on fresh copies.
"""

import json
from itertools import combinations
from math import log, sqrt

import numpy as np

from . import cell_space as s

N = 2**51
VISITS = (3, 7, 15, 18)
DATES = range(19, 24)
EPS = sqrt(log(2 * 2048 / 0.001) / (2 * N)) + 1e-10


def load(name):
    return json.loads((s.HERE / f"cell_{name}.json").read_bytes())


def readings(home, independent=False, visits=VISITS):
    from . import axis_tapes
    from . import axis_words as w

    src, _, start, labels = w.apparatus()
    u = w.calibrated_period() if independent else axis_tapes.native_period()
    hit = labels[:, home, None] == 1
    z = start[None]
    present = labels == 1
    later = []
    if independent:
        # Apply the individual periods in the independently calibrated order.
        for k in range(1, visits[-1] + 1):
            z = u @ z
            if k in visits:
                z = np.stack([z * ~hit, z * hit], 1).reshape(-1, 140, 20)
        a = start
        for k in range(1, 24):
            a = u @ a
            if k in DATES:
                later.append((abs(a.T) ** 2) @ present)
    else:
        for i, j in zip((0, *visits[:-1]), visits, strict=True):
            z = np.linalg.matrix_power(u, j - i) @ z
            z = np.stack([z * ~hit, z * hit], 1).reshape(-1, 140, 20)
        for k in DATES:
            a = np.linalg.matrix_power(u, k) @ start
            later.append((abs(a.T) ** 2) @ present)
    local = (abs(z) ** 2).sum(1).T
    future = np.stack(later, 1)
    for x in [local, future]:
        np.testing.assert_allclose(x, x[::-1], rtol=0, atol=1e-12)
        np.testing.assert_allclose(x.sum(-1), 1, rtol=0, atol=1e-12)
    return src, local[:10], future[:10]


def sample():
    from . import axis_words as w

    radius = load("radius")
    arms = np.vstack([np.ones(10) / 10, radius["six_recipes"]])
    clock = load("clock")
    out = []
    for i, home in enumerate(w.HOMES):
        src, local, future = readings(home)
        assert json.loads(json.dumps(src)) == radius["source"] == clock["source"]
        tags = {d: t for t, d in clock["receivers"][i]["dates"].items()}
        rng = np.random.default_rng(842701 + i)

        def draws(a, rng=rng):
            return (
                np.stack(
                    [
                        rng.multinomial(N, row / row.sum())
                        for row in a.reshape(-1, a.shape[-1])
                    ]
                )
                .reshape(a.shape)
                .tolist()
            )

        out.append(
            {
                "observer": src["holders"][home],
                "home_tags": [tags[j] for j in VISITS],
                "terminal_tags": [tags[j] for j in DATES],
                "calibration_words": draws(local),
                "calibration_sites": draws(future),
                "words": draws(arms @ local),
                "held": draws((arms @ future.reshape(10, -1)).reshape(-1, 5, 7)),
            }
        )
    return {
        "source": src,
        "trials": N,
        "scope": "Simulated conditional comparisons. Each binary word is read on one copy. Each later position comparison uses its own freely evolving copies. Calibration counts use ten labelled sharp launches. Seven blind sets comprise the centre and six mixtures in cell_radius.json. Held counts are never input to predictions.",
        "panels": out,
    }


def hull(points, radius):
    """Five means. Two triangulations count each simplex exactly once."""
    volume = error = 0.0
    for q in combinations(range(5), 4):
        a, b, c = points[list(q[1:])] - points[q[0]]
        volume += abs(a @ np.cross(b, c))
        e = 2 * radius
        for x, y in ((a, b), (b, c), (c, a)):
            error += e * np.linalg.norm(np.cross(x, y)) + e**2 * np.linalg.norm(x)
        error += e**3
    return volume / 12, error / 12 + 1e-12


def four_volume(points, radius, duration):
    """Five equally spaced observations, with translations and drift removed."""
    design = np.stack((np.ones(5), np.arange(5) - 2), axis=1)
    basis = np.linalg.qr(design, mode="complete")[0][:, 2:]
    sv = np.linalg.svd(basis.T @ points, compute_uv=False)
    error = sqrt(5) * radius + 1e-12
    fixed = sqrt(50) / 24
    lo = max(0, float(np.prod(np.maximum(sv - error, 0)) * fixed) - 1e-14)
    hi = float(np.prod(sv + error) * fixed) + 1e-14
    return {"per_return": [lo, hi], "modular": [lo * duration[0], hi * duration[1]]}


def frame(survey):
    # Use only the palette-separated measured distances. Fix the same
    # orientation convention on the four public names at both receivers.
    a = np.asarray(survey["coefficients"])
    d = a[:, :, 0] + a[:, :, 1] / sqrt(5)
    X, _ = s.recover(d, [0, 1, 2, 6])
    return X - X.mean(0)


def frequencies(raw):
    v = np.asarray(raw)
    if not np.issubdtype(v.dtype, np.integer) or v.min() < 0 or np.any(v.sum(-1) != N):
        raise ValueError("Invalid counts")
    return v / N


def forecast(calibration_words, calibration_sites, words, X):
    A = frequencies(calibration_words)
    T = frequencies(calibration_sites)
    Y = frequencies(words)
    sigma = float(np.linalg.svd(A, compute_uv=False)[-1] - sqrt(160) * EPS)
    if sigma <= 0:
        raise ValueError("Four local readings cannot resolve the preparation family")
    # Map the word difference from the calibration average directly to
    # predictions. No later counts or identities of the blind arms enter.
    C = np.linalg.pinv(A) @ (T - T.mean(0)).reshape(10, -1)
    residual = np.linalg.norm(A @ C - (T - T.mean(0)).reshape(10, -1))
    assert residual < 1e-10
    P = T.mean(0) + ((Y - A.mean(0)) @ C).reshape(-1, 5, 7)
    C = C.reshape(16, 5, 7).transpose(1, 0, 2)
    radius = sqrt(7) * EPS + 8 * EPS * max(np.linalg.norm(C, 2, axis=(1, 2))) + 1e-10
    dx = (
        sqrt(7) * EPS * np.linalg.norm(X, 2)
        + 8 * EPS * max(np.linalg.norm(C @ X, 2, axis=(1, 2)))
        + 1e-9
    )
    points = P @ X
    volumes = [hull(row, dx) for row in points]
    return {
        "word_min_singular_lower": sigma,
        "probability_l2_error": float(radius),
        "mean_l2_error": float(dx),
        "probabilities": P.tolist(),
        "positions": points.tolist(),
        "steps": np.diff(points, axis=1).tolist(),
        "volumes": [{"estimate": float(x), "error": float(y)} for x, y in volumes],
    }


def compare(raw, X, dates, duration):
    assert [dates[t] for t in raw["home_tags"]] == list(VISITS)
    assert [dates[t] for t in raw["terminal_tags"]] == list(DATES)
    pred = forecast(raw["calibration_words"], raw["calibration_sites"], raw["words"], X)
    spacetime = [
        four_volume(row, pred["mean_l2_error"], duration)
        for row in np.asarray(pred["positions"])
    ]
    P = np.asarray(pred["probabilities"])
    steps = np.asarray(pred["steps"])
    changes = (steps[1::2, 0] - steps[2::2, 0]) / 2
    floor = (
        np.linalg.svd(changes, compute_uv=False)[-1]
        - 2 * sqrt(3) * pred["mean_l2_error"]
    )
    if floor <= 0:
        raise ValueError("Three launch directions are unresolved")
    held = frequencies(raw["held"])
    diff = np.linalg.norm(P - held, axis=-1).max()
    allowance = pred["probability_l2_error"] + sqrt(7) * EPS
    if diff > allowance:
        raise ValueError("Unmonitored endpoint comparison failed")
    actual = [
        hull(row, sqrt(7) * EPS * np.linalg.norm(X, 2) + 1e-11) for row in held @ X
    ]
    for p, (v, e) in zip(pred["volumes"], actual, strict=True):
        assert abs(p["estimate"] - v) <= p["error"] + e
        p.update(held=float(v), held_error=float(e))
    for q, row in zip(spacetime, held @ X, strict=True):
        # Independent determinant check with consecutive increments.
        augmented = np.column_stack([np.diff(row, axis=0), np.ones(4)])
        direct = float(abs(np.linalg.det(augmented)) / 24)
        reading = four_volume(
            row, sqrt(7) * EPS * np.linalg.norm(X, 2) + 1e-11, duration
        )
        assert reading["per_return"][0] <= direct <= reading["per_return"][1]
        lo, hi = q["per_return"]
        if max(lo, reading["per_return"][0]) > min(hi, reading["per_return"][1]):
            raise ValueError("Incompatible four-volumes")
        q.update(held_per_return=direct, held_modular=reading["modular"])
    return {
        "observer": raw["observer"],
        "four_volumes": spacetime,
        **pred,
        "third_half_difference_singular_lower": float(floor),
        "max_held_probability_l2": float(diff),
        "held_probability_allowance": float(allowance),
    }


def make():
    records = load("home")
    hulls = load("hull")
    clock = load("clock")
    assert (
        records["source"] == hulls["source"] == clock["source"]
        and records["trials"] == N
    )
    out = []
    for raw, geo, c in zip(
        records["panels"], hulls["panels"], clock["receivers"], strict=True
    ):
        assert raw["observer"] == geo["observer"] == c["receiver"]
        out.append(
            compare(
                raw,
                frame(geo["with_common_finite_directions"]),
                c["dates"],
                c["modular_per_visit"],
            )
        )
    return {
        "source": records["source"],
        "scope": "Two separate four-bit local word experiments on sharp-launch mixtures and their complements. Pooled survey and terminal rates used only for calibration and comparison. Positions use the common four marker convention. Steps are per matched reference return.",
        "entry_error": EPS,
        "panels": out,
    }


if __name__ == "__main__":
    import sys

    print(
        json.dumps(
            sample() if "--sample" in sys.argv else make(), indent=1, allow_nan=False
        )
    )
