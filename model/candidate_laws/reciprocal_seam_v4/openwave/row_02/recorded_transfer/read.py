"""Prediction from terminal counts only. No generator or launch amplitudes."""

from math import log, sqrt

import numpy as np

from ...row_26.neutral_collision import modes
from .detector import DRAWS, TRAIN, FUTURE, DIRECTIONS

BUDGET = 65536
ERROR = sqrt(log(2*BUDGET/.01)/(2*DRAWS))+1e-10
BOUND = 1+4*sqrt(2)
TOL = 2*ERROR*(1+BOUND)
MODE_ERROR = ERROR*np.array([1, 5/3, 2/sqrt(3), 2/sqrt(3)])


class IncompatibleHistory(ValueError):
    """The pilot span fails to explain a measured history within tolerance."""


def rate(counts):
    v = np.asarray(counts)
    if v.dtype.kind not in "iu" or np.any(v < 0) or np.any(v > DRAWS):
        raise ValueError("Invalid trial counts")
    return v/DRAWS


def contrast(counts):
    data = rate(counts)
    if data.ndim < 2 or data.shape[-2] != 2:
        raise ValueError("Missing park or deliver arm")
    return data[..., 1, :]-data[..., 0, :]


def price(p, dp, q, dq):
    """Signed action difference per admission, with uncertain normalization."""
    if p <= dp:
        raise ValueError("Admission probability unresolved")
    ends = [(q+i*dq)/(p+j*dp) for i in (-1, 1) for j in (-1, 1)]
    return [float(min(ends)), float(max(ends))]


def sign_readings(counts):
    rates = rate(counts)
    rates[:, 3] = 2*rates[:, 3]-1
    return np.stack([modes(x) for x in rates])


def depth(values, errors):
    """Enclose sqrt(det K)/K22 only for resolved interior readings."""
    a, b, x, y = values
    da, db, dx, dy = errors
    low = (a-da)*(b-db)-(abs(x)+dx)**2-(abs(y)+dy)**2
    high = (a+da)*(b+db)-max(abs(x)-dx, 0)**2-max(abs(y)-dy, 0)**2
    if b <= db or low <= 0:
        return None
    return [sqrt(low)/(b+db), sqrt(high)/(b-db)]


def predictor(pilots, weights, receiver, signs):
    flags, records, scores = pilots
    history = contrast(records[:, :, receiver, :])
    y = history[:, :TRAIN].T
    if y.shape != (TRAIN, 9) or np.linalg.svd(y, compute_uv=False)[-1] <= 2*ERROR*sqrt(y.size):
        raise ValueError("Insufficient independent pilot responses")
    left = np.linalg.pinv(y)
    if np.linalg.norm(left @ y-np.eye(9), ord=np.inf) > 1e-10:
        raise ValueError("Unstable left inverse")
    # Predict these rows independently for each reader.
    rows = np.vstack([rate(flags), contrast(scores) @ weights, history[:, TRAIN:].T,
                      sign_readings(signs).T])
    coeff = rows @ left
    meter_error = 2*sum(weights)*ERROR
    allowances = np.array([ERROR, meter_error, *([2*ERROR]*len(FUTURE)), *MODE_ERROR])
    radii = BOUND*(allowances+abs(rows-coeff @ y).max(axis=1))
    radii += TOL*abs(coeff).sum(axis=1)+1e-10
    residual = np.eye(TRAIN)-y @ left
    residual_limit = TOL*abs(residual).sum(axis=1)
    residual_limit += BOUND*abs(residual @ y).max(axis=1)+1e-10

    def predict(counts):
        v = contrast(counts)
        if v.shape != (TRAIN,):
            raise ValueError("Incorrect history length")
        if np.any(abs(residual @ v) > residual_limit):
            raise IncompatibleHistory("History outside pilot response")
        prediction = coeff @ v
        p, q, *forecast = prediction[:-4]
        return dict(admission=[p-radii[0], p+radii[0]],
                    price=price(p, radii[0], q, radii[1]),
                    future=[[x-e, x+e] for x, e in zip(forecast, radii[2:-4], strict=True)],
                    modes=prediction[-4:], errors=radii[-4:],
                    depth=depth(prediction[-4:], radii[-4:]))
    return predict


def overlaps(a, b):
    return max(a[0], b[0]) <= min(a[1], b[1])


def assess(panel):
    flags, records, actions = panel["held"]
    weights = panel["weights"]
    readers = [predictor(panel["pilots"], weights, r, panel["signs"][:9]) for r in range(2)]
    results = {}
    for i, label in enumerate(panel["names"]):
        p = rate(flags[i])
        q = contrast(actions[i]) @ weights
        check = price(p, ERROR, q, 2*sum(weights)*ERROR)
        forecasts = []
        for r, predict in enumerate(readers):
            row = predict(records[i, :, r, :TRAIN])
            later = contrast(records[i, :, r, TRAIN:])
            row["confirmed"] = (
                overlaps(row["admission"], [p-ERROR, p+ERROR])
                and overlaps(row["price"], check))
            row["hits"] = sum(overlaps(interval, [x-2*ERROR, x+2*ERROR])
                              for interval, x in zip(row["future"], later, strict=True))
            try:
                predict(panel["control"][i, :, r, :TRAIN])
            except IncompatibleHistory:
                row["reject_half"] = True
            else:
                row["reject_half"] = False
            forecasts.append(row)
        results[label] = dict(direct_price=check, flag=p, forecasts=forecasts)
    for label, series in zip(DIRECTIONS, panel["directions"], strict=True):
        forecasts = [predict(series[:, r, :TRAIN]) for r, predict in enumerate(readers)]
        results[label] = dict(forecasts=forecasts)
    direct = sign_readings(panel["signs"][9:])
    for row, values in zip(results.values(), direct, strict=True):
        row["direct_modes"] = values
        for forecast in row["forecasts"]:
            forecast["signs_agree"] = bool(np.all(
                abs(forecast["modes"]-values) <= forecast["errors"]+MODE_ERROR))
    return results


def rank_margin(results, receiver):
    """Lower bound on the fourth singular value using only receiver forecasts."""
    rows = [results[name]["forecasts"][receiver]
            for name in ("direction", "phase", "twinA", "twinB")]
    smallest = np.linalg.svd([r["modes"] for r in rows], compute_uv=False)[-1]
    return float(smallest-np.linalg.norm([r["errors"] for r in rows]))


def tag_margin(panel, receiver):
    """Train a two-setting discriminator at a common stop chosen after the pilot."""
    i = panel["names"].index("twinA")
    j = DIRECTIONS.index("centre")
    twin = contrast(panel["held"][1][i, :, receiver, :TRAIN])[9]
    centre = contrast(panel["directions"][j, :, receiver, :TRAIN])[9]
    return dict(threshold=(twin+centre)/2, higher="twinA" if twin > centre else "centre",
                margin=abs(twin-centre)/2-2*ERROR)
