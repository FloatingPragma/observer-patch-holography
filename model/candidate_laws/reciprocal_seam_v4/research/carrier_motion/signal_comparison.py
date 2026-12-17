"""Open both clocks, the precomputed forecast and the two other instruments."""

import json
from fractions import Fraction as F
from functools import cache

import numpy as np

from . import kinematic_bounds as cb
from . import signal_forecast as sf
from . import signal_reader as sr
from . import surface_kernel as sky
from .registration import digest


def error(x):
    return float(np.max(np.abs(x)))


def tidy(x):
    return np.round(x, 10).tolist()


def partial_order():
    """One event per joint visit. Each cites the last at either participant."""
    last = {}
    edges = []
    parents = []
    closure = []
    for k in (1, 0, 2, 3) * 6:
        owners = (k, k + 1)
        j = len(edges)
        edges.append("ABCDE"[k : k + 2])
        inputs = {last[h] for h in owners if h in last}
        parents.append(sum(1 << i for i in inputs))
        closure.append(inputs.union(*(closure[i] for i in inputs)))
        for h in owners:
            last[h] = j
    for i in range(len(edges)):
        for j in range(i):
            if j not in closure[i]:
                assert set(edges[i]).isdisjoint(edges[j])

    @cache
    def orders(done):
        if done == (1 << len(edges)) - 1:
            return 1
        return sum(
            orders(done | 1 << i)
            for i, p in enumerate(parents)
            if (done >> i) & 1 == 0 and p & done == p
        )

    return {
        "event_order_for_display": edges,
        "cited_events_zero_based": [
            [j for j in range(i) if (v >> j) & 1] for i, v in enumerate(parents)
        ],
        "comparable_pairs": sum(map(len, closure)),
        "admissible_orders": orders(0),
    }


def calibration(cal):
    out = []
    cost = np.minimum(5, np.arange(1, 8))
    for end in (0, 1):
        marginal = sr.local(cal, end)
        times = marginal @ cost
        m = marginal[1:, sr.SLOTS]
        inv = cb.inverse(m)
        assert np.array_equal(np.vectorize(F, otypes=[object])(m) @ inv, np.eye(4))
        # A linear combination of the four timing rates returns the
        # orthogonal coefficient, without measuring a launch success.
        out.append(
            {
                "twice_loaded_means_in_visits": [str(F(x)) for x in times[3:]],
                "slope_in_visits": str(F(times[4] - times[3])),
                "mean_in_writes": [str(F(3 * x - 1 + end)) for x in times[3:]],
                "solving_slots": [x + 1 for x in sr.SLOTS],
                "other_coefficients": [str(x) for x in inv[:, -1]],
                "first_contrast_visit": 1
                + int(np.flatnonzero(marginal[3] != marginal[4])[0]),
                "first_release_support": [
                    1 + int(np.flatnonzero(p)[0]) for p in marginal[1:]
                ],
            }
        )
    return out


def timing(names, cal, tape, bank):
    points = []
    ranges = []
    rows = []
    for end, refs in enumerate(sr.FRAMES):
        own = sr.local(tape, end)
        read = sr.recover(sr.local(cal, end), own)
        gram = read["overlap"]
        pos, minor = sr.geometry(gram, names, refs)
        measured = np.diag(gram)[:, None] + np.diag(gram) - 2 * gram
        reconstructed = np.sum((pos[:, None] - pos[None, :]) ** 2, axis=-1)
        test = [i for i, key in enumerate(names) if key not in refs]
        withheld = np.ix_(test, test)
        vel = sr.motion(pos)
        predicted = sr.joint(read["weights"], cal)
        delta = pos[1::2] - pos[::2]
        cov = sr.cosh(read["other"])
        points.append(pos)
        ranges.append(cov)
        rows.append(
            {
                "anchors": refs,
                "positions": tidy(pos),
                "velocities_per_write": tidy(vel),
                "anchor_determinant": float(np.linalg.det(minor)),
                "initial_volume_squared": float(
                    np.linalg.det(pos[[8, 10, 12]] - pos[0]) ** 2
                ),
                "displacement_volume_squared": float(
                    np.linalg.det(delta[1:4] - delta[0]) ** 2
                ),
                "prior_to_clock_comparison": {
                    "max_held_out_squared_distance_error": error(
                        (reconstructed - measured)[withheld]
                    ),
                    "max_joint_error": error(predicted - tape),
                    "max_error_at_other_observer": error(
                        sr.local(predicted - tape, 1 - end)
                    ),
                    "all_first_slot_probabilities": [
                        float(own[..., 0].min()),
                        float(own[..., 0].max()),
                    ],
                    "max_joint_factorization_error": error(
                        tape
                        - sr.local(tape, 0)[..., None] * sr.local(tape, 1)[..., None, :]
                    ),
                },
            }
        )
    # Both teams use the same four correspondences solely to register
    # their finished maps. Do not rotate, reflect or rescale after this fit.
    ids = [names.index(t) for t in sr.FRAMES[0]]
    a, b = points
    r, t = sr.transform(a, b, ids)
    return {
        "bank": bank,
        "receivers": rows,
        "first_to_second": {
            "rotation_or_reflection": tidy(r),
            "origin": tidy(t),
            "orthogonality_error": error(r @ r.T - np.eye(3)),
            "max_position_error": error(a @ r + t - b),
            "max_velocity_error": error(sr.motion(a) @ r - sr.motion(b)),
            "max_cosh_error": error(ranges[0] - ranges[1]),
        },
    }, np.stack(ranges)


def verify_sky(cal, tapes, ranges, names):
    # The timing reader needs neither sky angles nor joint terminal words.
    # Here those two instruments test its predictions on the same trials.
    meta = json.loads(sky.META.read_bytes())
    assert names == meta["stops"] and meta["records_sha256"] == digest(sky.RECORDS)
    raw = json.loads(sky.COLLISIONS.read_bytes())
    assert raw["apparatus_sha256"] == meta["links_sha256"]
    n = max(meta["orders"])
    weights = np.repeat(np.polynomial.legendre.leggauss(n)[1] / (4 * n), 2 * n)
    with np.load(sky.RECORDS, allow_pickle=False) as z:
        profiles = z[str(n)].astype(float)
    results = []
    for k, panel in enumerate(profiles):
        _, d, kernels = sky.integrate(panel, weights)
        _, _, p = sky.benchmark(raw, meta, k)
        for end in (0, 1):
            tau = sr.recover(sr.local(cal, end), sr.local(tapes[k], end))
            observed = ranges[k, end]
            optical = np.arccosh(np.maximum(1, observed))
            spectral = [
                error(kernels[f] - sky.factor(optical, f)) for f in sky.FREQUENCIES
            ]
            results.append(
                {
                    "centre": k,
                    "clock": end,
                    "max_angular_cosh_error": error(observed - np.cosh(d)),
                    "max_pair_frequency_error": error(p - (1 - tau["overlap"]) / 16),
                    "max_spectral_error": max(spectral),
                    "distance_first_last": float(optical[0, -1]),
                }
            )
    return results


def later():
    plan = json.loads(sf.FILE.read_bytes())
    meta, cal, panels = sr.load(sr.LATER)
    assert meta["forecast_sha256"] == digest(sf.FILE)
    assert plan["training_sha256"] == digest(sr.SOURCE)
    assert meta["panels"] == [[f"{i}.{k}" for i in range(9)] for k in plan["stops"]]
    observed = np.stack([p[0] for p in panels])
    out = []
    for left, right in np.array(plan["forecasts"]):
        laws = np.stack(
            [sr.joint(sr.weights(a, b), cal) for a, b in zip(left, right, strict=True)]
        )
        out.append(
            {
                "max_joint_error": error(laws - observed),
                "max_local_error": max(
                    error(sr.local(laws - observed, end)) for end in (0, 1)
                ),
            }
        )
    # For preparations with the same first position, condition on two
    # marks so differing input success alone cannot give the contrast.
    differences = []
    for end in (0, 1):
        own = sr.local(cal, end)
        earlier = sr.recover(own, sr.local(observed, end))
        other = (1 - earlier["overlap"]) / 2
        means = own @ np.minimum(5, np.arange(1, 8))
        values = means[3] + other * (means[4] - means[3])
        spread = np.ptp(values[:, :4], axis=1)
        k, j = np.unravel_index(np.argmax(spread), spread.shape)
        differences.append(
            {
                "left": [0, 1, 2, 3],
                "right": int(j),
                "write": plan["stops"][k],
                "mean_first_visit": tidy(values[k, :4, j]),
                "half_spread": float(spread[k, j] / 2),
            }
        )
    return {
        "pair_choices": int(np.prod(observed.shape[:3])),
        "per_receiver": out,
        "same_initial_position": differences,
    }


def run():
    meta, cal, (data,) = sr.load()
    first = meta["panels"][0].index("0.3")
    names = meta["panels"][0][first:]
    tape = data[:, first:, first:]
    results, measured = zip(
        *(timing(names, cal, t, k) for k, t in enumerate(tape)), strict=True
    )
    ranges = np.stack(measured)
    return {
        "manifest_sha256": meta["manifest_sha256"],
        "early_sha256": digest(sr.SOURCE),
        "later_sha256": digest(sr.LATER),
        "forecast_sha256": digest(sf.FILE),
        "angular_sha256": digest(sky.META),
        "pair_sha256": digest(sky.COLLISIONS),
        "contacts": partial_order(),
        "calibration": calibration(cal),
        "names": names,
        "fits": results,
        "change_of_centre_cosh_error": error(ranges[0] - ranges[1]),
        "surface_and_collision": verify_sky(cal, tape, ranges, names),
        "forecast": later(),
    }


if __name__ == "__main__":
    print(json.dumps(run(), indent=2))
