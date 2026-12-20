"""What the two home deliveries can independently check."""

import numpy as np
from ...chime import sphere
from ...unison import observer
from ..balance import observations
from .opening import chart, prepare, require


def read(sample, length, orientation, run):
    require(type(length) is int and length > 0, "length")
    answers = [observer.delivered(*sample, who, corner_bundle=True) for who in (0, 79)]
    log, tape, signs, first = answers[0]
    other = answers[1][-1]
    require(first["active_sha256"] == other["active_sha256"], "different deliveries")
    require(log["level"] == 1 and log["passes"] > length >= 1, "missing release")
    ballot = log["ballots"]
    opening, choices = prepare(ballot, orientation, run)
    require(np.array_equal(opening, log["initial_loads"]), "opening")
    _, _, f, _, path, r = chart(ballot)
    f, r = orientation * f, orientation * r
    _, _, flux, _, _, _, O, C, z, B = observations(log, tape, signs)
    expected = f if run else np.zeros_like(f)
    require((flux[:length] == expected).all(), "wrong current")
    codes = sphere._codes(log).reshape(len(ballot), -1, 3)
    require((codes[:, :length, 2] // 3 % 3 == opening[:, None]).all(), "incomplete return")
    require(np.all((tape["lo"][:length] - tape["hi"][:length]) * choices >= 0.0), "wrong sign")
    require(log["strict_repairs"] == 1, "missing settlement")

    # The walk prediction needs flux and two corner traces, never the closing
    # or the next opening. The projection onto all ring edges uses more loops.
    def forecast(g):
        weights = g @ B
        pred = float(flux[:length].sum(axis=0) @ g - (z[:length] @ weights).sum())
        allowance = float(2.4 * np.sum(np.abs(weights)))
        variance = float(length * (39.0 / 25.0) * (weights @ weights))
        return pred, variance, allowance

    def meter(g):
        pred, var, allowance = forecast(g)
        close = float(C[length - 1] @ g)
        next_open = float(O[length] @ g)
        value = (close + next_open) / 2
        noise = float(1.5 * (g @ g))
        return dict(
            close=close,
            next_open=next_open,
            reading=value,
            se=noise**0.5,
            prediction=pred,
            prediction_se=var**0.5,
            residual=(value - pred) / (var + noise) ** 0.5,
            allowance=allowance,
            minimum=length * (float(expected @ g) - allowance),
            maximum=length * (float(expected @ g) + allowance),
        )

    start = O[:length] @ expected
    end = C[:length] @ expected
    n = int(expected @ expected)
    return dict(
        writes=log["passes"],
        signed_offers=int(np.count_nonzero(choices)),
        walk=list(map(int, path)),
        four=meter(r),
        all=meter(f),
        transfer_first=float((2 * start + n).sum() / 12),
        first_se=(length * n / 12) ** 0.5,
        midpoint=float((start + end).sum() / 12),
        mid_se=(length * n / 24) ** 0.5,
        signs=int(np.count_nonzero(signs)),
        receipts=[first, other],
    )
