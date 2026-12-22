"""Fit finite charts to paired responses and score clocks on separate launches."""

from hashlib import sha256
import argparse
import json
import numpy as np
from scipy.optimize import least_squares
from . import paired
from . import pulse

LAUNCHES = (10, 16, 22)
AXES = [(1, 1), (2, 2), (2, 3), (4, 4), (3, 3), (3, 2), (5, 5), (6, 6)]
STOP = 40


def fits(d, e):
    i, k = np.triu_indices(len(d), 1)
    _, initial = paired.embed(d)

    def stress(points):
        return np.linalg.norm(points[i] - points[k], axis=1)

    a = np.sqrt(d[i, k].clip(min=0))
    b = np.sqrt(e[i, k].clip(min=0))
    fits = {}
    for dim in [1, 2, 3, 4]:

        def residual(v):
            return stress(v.reshape(-1, dim)) - a

        res = least_squares(residual, initial[:, :dim].ravel(), max_nfev=100)
        pos = res.x.reshape(-1, dim)
        pred = stress(pos)
        fits[str(dim)] = dict(
            train=float(np.linalg.norm(a - pred) / np.linalg.norm(a)),
            repeat=float(np.linalg.norm(b - pred) / np.linalg.norm(b)),
            max_error=float(np.max(abs(pred - b))),
            fit_points=pos.tolist(),
        )
    return fits


def clock(g):
    # Each age has its own pulse trial or, by time translation, lag measurement.
    return g.diagonal(axis1=-2, axis2=-1) / g[1].diagonal(axis1=-2, axis2=-1)


def periods(rate, sites):
    # Equal-weight mean of the local periods, inverted for the joint clock.
    return 2 / (1 / rate[:, 0, sites[0]] + 1 / rate[:, 1, sites[1]])


def duration(rate, t1, t2):
    if t1 < 0 or t2 <= t1 or t2 >= len(rate):
        raise ValueError
    return float((rate[t1:t2].sum() + rate[t1 + 1 : t2 + 1].sum()) / 2)


def trial(log, t):
    p, g, c = paired.load(log, "launch" + str(t))
    if int(p["launch"]) != t:
        raise ValueError("mismatched launch")
    # Use raw unsmoothed positions for first threshold. Reset local baselines.
    raw = paired.response(log, p, smooth=0)[0]
    raw = raw - raw[t]
    high = raw[:, :, 0, :] > 0.037
    high[: t + 1] = False
    if not high.any(axis=0).all():
        raise ValueError("unresolved pulse")
    arrivals = high.argmax(axis=0)
    response = g - g[t]
    numerator = response[-1].diagonal(axis1=-2, axis2=-1)
    denominator = response[t + 1].diagonal(axis1=-2, axis2=-1)
    ratio = numerator / denominator
    return dict(
        launch=t,
        tagged_arrivals=arrivals.tolist(),
        rate=ratio.tolist(),
        mean_rate=float(ratio.mean()),
        min_rate=float(ratio.min()),
        max_rate=float(ratio.max()),
        other_arm_noise=float(abs(c).max()),
        preparation_digest=str(p["preparation_digest"]),
    )


def train(curve, experiments, fit_ranges):
    result = []
    # The previous independently measured lag is a calibration of the same
    # return rule. Compare the time reflected and forward references explicitly.
    t = np.array([e["launch"] for e in experiments])
    for i, sites in enumerate(AXES):
        if tuple(paired.PAIRS[i + 1]) != sites:
            raise ValueError("calibration index")
        arrival = np.array(
            [np.asarray(e["tagged_arrivals"])[[0, 1], sites] for e in experiments]
        )
        if not np.array_equal(arrival[:, 0], arrival[:, 1]):
            raise ValueError("unmatched arrivals")
        a = arrival[:, 0]
        rays = []
        for start, end in [(0, 1), (1, 2), (0, 2)]:
            em = periods(curve[1:], (0, 0))
            recv = periods(curve[1:], sites)
            expansion = duration(recv[::-1], a[start], a[end]) / duration(
                em[::-1], t[start], t[end]
            )
            contraction = duration(recv, a[start] - 1, a[end] - 1) / duration(
                em, t[start] - 1, t[end] - 1
            )
            expected = np.log((STOP - a[start]) / (STOP - a[end])) / np.log(
                (STOP - t[start]) / (STOP - t[end])
            )
            projected = fit_ranges[i + 1]
            forecast = np.log(
                (STOP - t[start] - projected) / (STOP - t[end] - projected)
            ) / np.log((STOP - t[start]) / (STOP - t[end]))
            rays.append(
                dict(
                    start=int(t[start]),
                    end=int(t[end]),
                    growth=expansion,
                    release_clock=contraction,
                    end_clock_prediction=expected,
                    range_based_prediction=forecast,
                    counts=(a[end] - a[start]) / (t[end] - t[start]),
                )
            )
        result.append(
            dict(
                sites=sites,
                travel_counts=(a - t).tolist(),
                predicted_range=fit_ranges[i + 1],
                intervals=rays,
            )
        )
    return result


def report():
    log = json.loads((pulse.ROOT / "home.json").read_text())
    out = paired.run()
    _, g, _ = paired.load(log, "primary")
    _, h, _ = paired.load(log, "repeat")
    d = np.array(out["geometry"]["squared_ranges"])
    e = paired.ranges(h)[0]
    out["least_squares"] = fits(d, e)
    fit = np.array(out["least_squares"]["3"]["fit_points"])
    cal = np.linalg.norm(fit - fit[0], axis=-1)
    out["terminal"] = [trial(log, t) for t in LAUNCHES]
    out["trains"] = train(clock(h), out["terminal"], cal)
    out["first_trigger_rmse"] = float(
        np.mean(
            [(r["predicted_range"] - r["travel_counts"][0]) ** 2 for r in out["trains"]]
        )
        ** 0.5
    )
    a = out["terminal"]
    rates = [x["mean_rate"] for x in a]
    out["end_scale_ratio"] = rates[-1] / rates[0]
    out["elapsed_power"] = float(
        np.polyfit(np.log(STOP - np.array(LAUNCHES)), np.log(rates), 1)[0] * -1
    )
    out["files"] = {
        f.name: sha256(f.read_bytes()).hexdigest()
        for f in sorted(paired.ROOT.glob("*.npz"))
    }
    return out


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    dest = paired.ROOT.parent / "survey.json"
    out = report()
    if args.write:
        dest.write_text(
            json.dumps(
                out,
                indent=2,
                sort_keys=True,
                allow_nan=False,
                default=lambda v: v.item(),
            )
            + "\n"
        )
    elif json.loads(dest.read_text())["files"] != out["files"]:
        raise ValueError("changed paired inputs")
    print(
        [v["repeat"] for v in out["least_squares"].values()], out["first_trigger_rmse"]
    )
    print(out["end_scale_ratio"], out["elapsed_power"])
    print(out["trains"][2])
