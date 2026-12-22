"""One-sided detector uncertainty including the common meters of work and power."""

import json
import numpy as np
from .end import (
    HERE,
    ROOT,
    PRICES,
    CUTS,
    PIN,
    prices,
    response,
    records,
    limits,
    final,
)

TAIL = 0.0025
N = 16


def arm(info, tape):
    _, _, f, mesh = response.observed(info, tape)
    if len(f) <= CUTS:
        raise ValueError("expected terminal cuts beyond shared first close")
    B = prices.kick_matrix(mesh)
    eig, U = prices.basis(B.shape, tuple(B.indices), tuple(B.indptr), tuple(B.data))
    y, z = prices.instruments(tape)
    lag = np.zeros_like(f)
    lag[:-1] = f[1:]
    cov = {}
    # Weights on the independent electric and corner readings for the work.
    for p, w in (("first", lag / 6), ("mid", (lag + f) / 12)):
        eta = prices.calibrate(B, w)
        electric = 3 * ((w - prices.adjoint(eta))[-CUTS:] @ U)
        # Both the work and the measured increments use -B times loop noise.
        loop = prices.LOOP_VAR * (eta[1 - CUTS :] @ U) * eig
        cov[p] = electric, loop
    close = y[-CUTS:] @ U
    delta = (f[1 - CUTS :] - (B @ z[1 - CUTS :].T).T) @ U
    var = np.full(len(eig), 3.0)
    x = close[0]
    cross = {p: d[0][0] for p, d in cov.items()}
    for j in range(1, CUTS):
        prior = var + prices.LOOP_VAR * eig
        hold = 3 / (prior + 3)
        x = hold * (x + delta[j - 1]) + (1 - hold) * close[j]
        for p, (electric, loop) in cov.items():
            cross[p] = hold * (cross[p] + loop[j - 1]) + (1 - hold) * electric[j]
        var = hold * prior
    v = float(var.max())
    weight = np.sqrt(np.where(v - var < 1e-13, 0, v - var) / (3 - var))
    x += weight * (close[-1] - x)
    for p in cov:
        cross[p] += weight * (cov[p][0][-1] - cross[p])
    np.testing.assert_allclose(x @ x, final(info, tape)["combined"], atol=1e-10)
    return x, v, cross


def bound(x, v, c, sign, w, variance):
    b = 1 / (12 * N)
    s2 = variance - v * (c @ c)
    assert s2 >= 0
    obs = w - b * (sign @ x**2)
    score = prices.sq(c - 2 * b * sign * x) / (4 * b * b * v)
    _, upper = limits(score, len(x), TAIL)
    if upper is None:
        raise ValueError("score below blank")
    linear = 4 * b * b * v * v * upper
    quadratic = 2 * len(x) * (b * v) ** 2
    total = s2 + linear + quadratic
    t = np.log(1 / TAIL)
    penalty = np.sqrt(2 * total * t) + 2 * b * v * t
    return dict(
        residual=obs,
        projected_work_variance=variance - s2,
        independent=s2,
        score=score,
        upper=upper,
        linear=linear,
        quadratic=quadratic,
        error=penalty,
        lower=obs - penalty,
    )


def run():
    work = json.loads((HERE / "results.json").read_bytes())
    terminal = json.loads((HERE / "end.json").read_bytes())
    if (
        PIN != records.booking.digest(ROOT / "manifest.json")
        or work["manifest"] != PIN
        or terminal["manifest"] != PIN
    ):
        raise ValueError("wrong settlements")
    xx, sign, vars0 = [], [], []
    coefficients = {p: [] for p in PRICES}
    for key, i, t in records.cases(ROOT):
        _, name, side = key.split("/")
        more = work["cases"][name]["contrast"]["more"]
        direction = 1 if more == side else -1
        a, var, cov = arm(i, t)
        for p in PRICES:
            coefficients[p].append(direction * cov[p] / (N * var))
        xx.append(a)
        sign.append(np.full_like(a, direction))
        vars0.append(var)
    assert len(set(vars0)) == 1 and len(xx) == 2 * N
    x, S = np.concatenate(xx), np.concatenate(sign)
    assert S.sum() == 0
    reports = {}
    for p in PRICES:
        w = work["pooled"]["mean"][p]["joint"]
        reports[p] = bound(
            x, vars0[0], np.concatenate(coefficients[p]), S, w["value"], w["se"] ** 2
        )
        ref = terminal["tests"]["combined"]["residual"][p]["value"]
        np.testing.assert_allclose(reports[p]["residual"], ref, atol=1e-10)
    return dict(
        manifest=PIN,
        plan=records.booking.digest(HERE / "JOINT.md"),
        tail=TAIL,
        modes=len(x),
        variance=vars0[0],
        prices=reports,
    )


if __name__ == "__main__":
    data = run()
    (HERE / "joint.json").write_text(json.dumps(data, indent=1, allow_nan=False) + "\n")
    print(data)
