"""Round cuts on the measured displacement register and on trial space forms.

Three different questions are kept separate. (1) Can the actual 317
centres sample the moving tag uniformly? (2) Can the two teams sweep
uniform *questions* using their spatial readings? (3) What happens if
the proper volume is fixed in a constant curvature comparison? The third
calculation assumes a proper ruler. No metric response is programmed in
the guide dynamics.
"""

import json
from math import cos, cosh, log, pi, sin, sinh, sqrt

import numpy as np
from scipy.integrate import quad
from scipy.optimize import brentq

from . import registration, rim_positions

HERE = registration.HERE
R0 = 2.0
V0 = 4 * pi * R0**3 / 3
SEED = 2160212
N = 2**18


def sc(k, r):
    if k == 0:
        return r, 1.0
    u = sqrt(abs(k))
    s, c = (sin, cos) if k > 0 else (sinh, cosh)
    return s(u * r) / u, c(u * r)


def area(k, r):
    return 4 * pi * sc(k, r)[0] ** 2


def volume(k, r):
    return quad(lambda x: area(k, x), 0, r, epsabs=1e-12, epsrel=1e-12)[0]


def radius(k, v=V0):
    hi = pi / (2 * sqrt(k)) if k > 0 else (3 * v / (4 * pi)) ** (1 / 3) * 2
    if volume(k, hi) <= v:
        raise ValueError("Outside the single hemisphere comparison")
    return brentq(lambda x: volume(k, x) - v, 0, hi, xtol=1e-14)


def fraction(k, r, d):
    """Conditional on one endpoint lying inside. The other is terminal."""
    if d < 0 or r <= 0 or (k > 0 and 2 * r * sqrt(k) >= pi):
        raise ValueError("Ambiguous spatial arm")
    if d >= 2 * r:
        return 1.0
    t = d / 2
    s, c = sc(k, t)
    return (volume(k, t) + s * (area(k, r) - area(k, t)) / (2 * c)) / volume(k, r)


def slope(d, r=R0):
    """d(exterior volume)/d(area) at fixed proper volume about flat space."""
    if d >= 2 * r:
        return 0.0
    u = (d / (2 * r)) ** 2
    return d * (1 - u) * (1 - 2 * u / 3) / 4


def stations(x, names, guide, allowance):
    d = np.linalg.norm(x[:, None] - guide, axis=-1)
    margin = float(abs(d - R0).min())
    if margin <= allowance:
        raise ValueError("Unresolved station membership")
    ok = d[:, 0] < R0
    answers = (d[ok, 1:] > R0).astype(int)
    codes = answers @ [8, 4, 2, 1]
    # A 153 exterior answer always implies 288 exterior on these centres.
    assert (answers[:, 3] <= answers[:, 0]).all()
    u, v = (x[names.index(i)] for i in (32, 35))
    m = (u + v) / 2
    dist = np.linalg.norm(m - guide, axis=1)
    sq = (
        np.linalg.norm(u - guide, axis=1) ** 2 + np.linalg.norm(v - guide, axis=1) ** 2
    ) / 2 - (u - v) @ (u - v) / 4
    np.testing.assert_allclose(sq, dist**2, rtol=0, atol=1e-12)
    assert min(abs(dist - R0)) > allowance and dist[0] < R0
    extra = int((sq[1:] > R0**2) @ [8, 4, 2, 1])
    assert extra == 7
    old = sorted(set(map(int, codes)))
    nested = [0, 2, 6, 7, 15]
    assert set(nested) - set(old) == {extra}
    arm = np.linalg.norm(guide[1:] - guide[0], axis=1)
    p = np.array([fraction(0, R0, a) for a in arm])
    # Use only as a convex-hull feasibility check. The fitted weights
    # would use the target and never enter the independent scan.
    weights = np.diff([1, *p[[2, 1, 3, 0]], 0]) * -1
    assert min(weights) > 0
    np.testing.assert_allclose(
        weights @ ((np.array(nested)[:, None] >> np.arange(3, -1, -1)) & 1),
        p,
        atol=1e-14,
    )
    return {
        "inside_centres": int(ok.sum()),
        "margin": margin,
        "station_words": old,
        "unweighted": answers.mean(axis=0).tolist(),
        "flat_uniform": p.tolist(),
        "any_weight_max_error_lower": float(
            (p[3] - p[0]) / 2 - 3 * allowance / (4 * R0)
        ),
        "midpoint_word": extra,
        "midpoint_margin": float(min(abs(dist - R0))),
        "feasibility_only": {"words": nested, "weights": weights.tolist()},
    }


def sample_queries(guides, rotation, uncertainty, probabilities):
    # This seed and the query measure are independent of both sets of
    # displacements. Offsets specify questions in the frame of 152.
    rng = np.random.default_rng(SEED)
    z = rng.normal(size=(N, 3))
    z /= np.linalg.norm(z, axis=1)[:, None]
    z *= R0 * np.cbrt(rng.random((N, 1)))
    scans = []
    radius = sqrt(log(2 * 8 / 0.001) / (2 * N))
    for i, (g, eps) in enumerate(zip(guides, uncertainty, strict=True)):
        centres = (z if i == 0 else z @ rotation) + g[0]
        expected = []
        fractions = []
        errors = []
        bands = []
        for u in g[1:]:
            d = np.linalg.norm(u - g[0])
            trial = np.linalg.norm(centres - u, axis=1)
            expected.append(fraction(0, R0, d))
            fractions.append(float((trial > R0).mean()))
            bands.append(float((abs(trial - R0) <= eps).mean()))
            errors.append(abs(expected[-1] - fractions[-1]))
        assert max(errors) < radius
        scans.append(
            {
                "fraction": fractions,
                "band_mass": bands,
                "max_difference": max(errors),
                "max_unresolved_mass": max(bands),
                "observed_log_counts": [
                    float(log(3) * (p[1:] @ fractions)) for p in probabilities
                ],
            }
        )
    return {
        "seed": SEED,
        "placements": N,
        "risk_if_iid": 0.001,
        "simultaneous_sampling_allowance": radius,
        "teams": scans,
    }


def curves(distances, probabilities):
    trial = []
    for k in (-0.1, 0, 0.1):
        r = radius(k)
        p = np.array([fraction(k, r, d) for d in distances])
        trial.append(
            {
                "sectional_curvature": k,
                "volume": volume(k, r),
                "radius": r,
                "area": area(k, r),
                "terminal_outside": p.tolist(),
                "conditional_mean_log_counts": (log(3) * (probabilities @ p)).tolist(),
            }
        )
    vals = np.array([t["conditional_mean_log_counts"] for t in trial])
    assert np.all(np.diff(vals, axis=0) < 0)
    return {
        "scope": "Supplied curved geometry, equal proper volume, same calibrated arm lengths and terminal motion frequencies. Uniform proper-volume questions, independently of the letter.",
        "trials": trial,
        "flat_area_slopes_nats": (
            log(3) / V0 * (probabilities @ np.array([slope(d) for d in distances]))
        ).tolist(),
    }


def make():
    boxes = json.loads((HERE / "rim_boxes.json").read_bytes())
    signals = json.loads(rim_positions.DATA.read_bytes())
    assert boxes["sha256"]["rim_readings.json"] == registration.digest(
        rim_positions.DATA
    )
    coords, rotation, _, report = rim_positions.recover(signals)
    names = signals["targets"]
    ids = [names.index(x) for x in registration.GUIDE]
    guides = [p[ids] for p in coords]
    errors = [2 * row["position_radius"] + 1e-10 for row in report["panels"]]
    p = np.array([row["checked_positions"] for row in boxes["appointments"]])
    stations_data = [
        stations(x, names, g, e) for x, g, e in zip(coords, guides, errors, strict=True)
    ]
    assert stations_data[0]["station_words"] == stations_data[1]["station_words"]
    return {
        "scope": "2b. Radius-two sphere questions. Actual enrolled centres, weighted feasibility, random translated questions and curvature templates are separate calculations.",
        "source": boxes["source"],
        "inputs_sha256": {
            file: registration.digest(HERE / file)
            for file in ("rim_boxes.json", "rim_readings.json")
        },
        "receiver_allowances": errors,
        "registered": stations_data,
        "scan": sample_queries(guides, rotation, errors, p),
        "curvature": curves(np.linalg.norm(guides[0] - guides[0][0], axis=1), p),
    }


if __name__ == "__main__":
    print(json.dumps(make(), indent=1, allow_nan=False))
